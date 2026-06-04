# NW 全局比对代码逐板块讲解

这份文件只给自己看，目标是课堂抽查时能讲清楚三件事：算法为什么这样写、代码每个板块负责什么、现场如何运行并解释结果。

## 1. 现场演示顺序

建议先演示自测，再演示完整运行或展示已经生成的 Excel。

```powershell
python 提交文件1_NW_align.py --self-test
```

应该看到：

```text
Self-test passed.
Example A C vs A: score=-7, alignment=AC / A-
```

完整运行命令：

```powershell
python 提交文件1_NW_align.py
```

本机完整运行的典型输出：

```text
Loaded 125 FASTA records from uniprotkb_protein_name_myoglobin_standard20_A.fast.fasta
Running 7750 pairwise global alignments...
Wrote 7750 rows to 提交文件2_myoglobin_NW_results.xlsx
Elapsed time: 89.94 seconds
```

课堂如果时间紧，可以说：`--self-test` 用短序列证明核心算法能跑通；完整数据已经运行生成了 `提交文件2_myoglobin_NW_results.xlsx`，完整跑一次约 90 秒。

## 2. 文件整体结构

`提交文件1_NW_align.py` 是一个自包含脚本，只用 Python 标准库。

主要板块：

- 常量区：`GAP_OPEN = -11`，`GAP_EXTEND = -1`，`BLOSUM62_TEXT`。
- 数据结构：`FastaRecord` 保存一条 FASTA；`AlignmentResult` 保存一对序列的比对结果。
- 读取输入：`parse_fasta()` 读取 125 条 myoglobin，提取 UniProt ID。
- 核心算法：`nw_affine_align()` 实现带仿射 gap 的 NW 全局比对。
- 结果计算：`identity_values()` 计算两种 sequence identity。
- 复核函数：`score_alignment()` 从回溯后的两条序列重新算分。
- 批量比对：`pairwise_alignments()` 按 FASTA 顺序生成所有两两组合。
- Excel 输出：`write_results_xlsx()` 用标准库手写 `.xlsx`。
- 命令入口：`main()` 处理默认运行和 `--self-test`。

## 3. FASTA 读取逻辑

`parse_fasta(path)` 的逻辑：

1. 遇到 `>` 开头的行，说明一条新序列开始。
2. 把上一条序列的多行片段拼起来。
3. header 形如 `>sp|C0HJQ9|MYG_HYSCR ...`，用 `|` 分割后取第二段作为 UniProt ID。
4. 保持输入文件顺序不变，因为 Excel 行顺序必须按 FASTA 原顺序组合。

可以这样复述：我没有重新排序 FASTA，读入顺序就是后面双重循环输出顺序的依据。

## 4. 为什么要三个 DP 矩阵

普通 NW 一个矩阵只能表示“当前位置最优分数”，但是 gap opening 和 gap extension 分数不同，所以必须知道当前是不是正在 gap 里面。

代码里用了三个状态：

- `M[i][j]`：`seq1[i-1]` 和 `seq2[j-1]` 两个氨基酸互相对齐。
- `X[i][j]`：`seq1[i-1]` 对齐到 gap，也就是第二条序列这里是 `-`。
- `Y[i][j]`：gap 对齐到 `seq2[j-1]`，也就是第一条序列这里是 `-`。

这样就能区分：

- 第一次开 gap：加 `GAP_OPEN = -11`。
- gap 继续延长：加 `GAP_EXTEND = -1`。

gap 长度为 `L` 时，总惩罚是：

```text
-11 + (L - 1) * -1
```

## 5. 递推公式怎么讲

设 `S(a,b)` 是 BLOSUM62 中两个氨基酸的替换分。

### M 状态

当前位置两个氨基酸互相对齐，所以一定从左上角来：

```text
M[i][j] = max(M[i-1][j-1], X[i-1][j-1], Y[i-1][j-1]) + S(seq1[i-1], seq2[j-1])
```

意思是：不管上一步是什么状态，只要这一步是字符对字符，就加一个 BLOSUM62 替换分。

### X 状态

`X` 表示第二条序列出现 gap，所以消耗 seq1 的一个字符，不消耗 seq2：

```text
X[i][j] = max(
    X[i-1][j] + GAP_EXTEND,
    M[i-1][j] + GAP_OPEN
)
```

如果之前已经在 `X`，说明 gap 继续延长，加 `-1`。如果之前从 `M` 转过来，说明新开一个 gap，加 `-11`。

### Y 状态

`Y` 表示第一条序列出现 gap，所以消耗 seq2 的一个字符，不消耗 seq1：

```text
Y[i][j] = max(
    Y[i][j-1] + GAP_EXTEND,
    M[i][j-1] + GAP_OPEN
)
```

逻辑和 `X` 对称。

## 6. 初始化怎么讲

`M[0][0] = 0`，表示两个空序列对齐得分为 0。

第一列只能是 seq1 对 gap，所以初始化 `X[i][0]`：

```text
X[1][0] = -11
X[2][0] = -12
X[3][0] = -13
...
```

第一行只能是 gap 对 seq2，所以初始化 `Y[0][j]`。

不可能的状态设成一个很小的数 `NEG_INF`，避免它们被误选成最优路径。

## 7. 回溯怎么讲

代码不只保存分数矩阵，还保存了 `m_trace`、`x_trace`、`y_trace` 三个回溯矩阵。

从右下角 `(n, m)` 开始，先选 `M[n][m]`、`X[n][m]`、`Y[n][m]` 里分数最高的状态。

然后按状态回溯：

- 在 `M`：输出 `seq1[i-1]` 和 `seq2[j-1]`，然后 `i -= 1`，`j -= 1`。
- 在 `X`：输出 `seq1[i-1]` 和 `-`，然后 `i -= 1`。
- 在 `Y`：输出 `-` 和 `seq2[j-1]`，然后 `j -= 1`。

因为回溯是从末尾走到开头，所以最后要把两个输出列表 reverse。

平分时有固定优先级，所以同一份输入每次输出完全一致，不会随机变化。

## 8. identity 怎么算

先看回溯后的两条 aligned sequence，只统计同一列里两个字符完全相同、且都不是 gap 的位置。

```text
matches = count(aligned_seq1[k] == aligned_seq2[k] and aligned_seq1[k] != "-")
identity_by_seq1_length = matches / 原始seq1长度
identity_by_seq2_length = matches / 原始seq2长度
```

注意分母不是比对后长度，而是题目要求的第一条/第二条原始序列长度。

## 9. Excel 输出怎么讲

`write_results_xlsx()` 没有用 `openpyxl`、`pandas`、`xlsxwriter` 等第三方库。

`.xlsx` 本质上是一个 zip 包，里面有 XML 文件。代码用标准库 `zipfile` 写出：

- `[Content_Types].xml`
- `xl/workbook.xml`
- `xl/worksheets/sheet1.xml`
- `xl/styles.xml`
- 关系文件和文档属性文件

表格只有一个 sheet：`NW_results`。7 列正好对应作业要求：

1. 第一条序列 UniProt ID
2. 第二条序列 UniProt ID
3. NW affine 最终得分
4. 第一条含 gap 的回溯序列
5. 第二条含 gap 的回溯序列
6. 按第一条原始长度计算 identity
7. 按第二条原始长度计算 identity

## 10. 所有 pair 的顺序

代码里是双重循环：

```text
for i in range(len(records)):
    for j in range(i + 1, len(records)):
```

所以输出顺序就是：

```text
1-2, 1-3, ..., 1-125,
2-3, 2-4, ..., 2-125,
...
124-125
```

125 条序列一共有：

```text
125 * 124 / 2 = 7750
```

## 11. 老师可能问的问题

### 为什么不能只用一个矩阵？

因为仿射 gap 需要区分“新开 gap”和“延长 gap”。一个矩阵不知道当前位置是否已经在 gap 中，所以不能正确给 `-11` 和 `-1`。

### 这是全局比对还是局部比对？

这是全局比对。初始化边界允许整段前缀对 gap，最后从右下角结束；没有像 Smith-Waterman 那样把负分清零。

### BLOSUM62 在哪里？

在源码的 `BLOSUM62_TEXT`，启动时由 `parse_blosum62()` 转成字典，查分时用 `(aa1, aa2)` 作为 key。

### gap opening 和 extension 怎么保证？

从 `M` 进入 `X/Y` 时加 `GAP_OPEN=-11`；从 `X` 继续到 `X` 或从 `Y` 继续到 `Y` 时加 `GAP_EXTEND=-1`。

### Excel 的 score 怎么知道没错？

有 `score_alignment()` 复核函数，它从输出的两条含 gap 序列重新计算分数。校验时抽样复算过，和 Excel 第三列一致。

### 算法复杂度是多少？

两条长度分别为 `n` 和 `m` 的序列，DP 表大小是 `(n+1)*(m+1)`，三个状态矩阵，所以时间复杂度是 `O(nm)`，空间复杂度也是 `O(nm)`。

### 为什么现场完整运行要一段时间？

125 条序列要做 7750 次两两全局比对，每次都要填三张 DP 表。myoglobin 序列长度大约 96 到 154，本机完整运行约 90 秒。

## 12. 一分钟口头版

我实现的是 Needleman-Wunsch 全局比对，但 gap 用仿射惩罚，所以用了三个状态矩阵。`M` 表示两个氨基酸互相对齐，`X` 表示第二条序列是 gap，`Y` 表示第一条序列是 gap。字符对字符时从左上角三个状态取最大再加 BLOSUM62；进入 gap 时加 opening `-11`，延长同一个 gap 时加 extension `-1`。每个矩阵同时保存 traceback，所以最后从右下角最高分状态一路回溯，得到两条含 gap 的序列。identity 是在回溯结果里统计完全相同且非 gap 的列数，再分别除以两条原始序列长度。程序按 FASTA 顺序做所有两两组合，125 条序列共 7750 行，最后用标准库把结果写成 Excel。
