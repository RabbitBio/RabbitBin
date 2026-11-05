**从 assembly + 已有 BAM 到最终成员表的统一方案，2026-10-31 通用优化更新。**

正式入口是 [run_pipeline.py](run_pipeline.py)。验收仍采用 **冷输入的完整 wall time**：每次重算样本特征、marker、十个候选和最终成员表，固定公共 HMM 派生种子也在计时内重建。本轮没有新增按数据集名称、参考标签或 CPU 型号选择算法的分支；保持现有候选池、六轮模型迭代与接受阈值。Marine 超过 MetaCAT、以及追平原版运行时间的目标均尚未达到。

**同一最终版本，三套各两次冷读**

下表列入 `generic_optimization/final` 的全部六次复测，64 线程请求，每次使用新输出目录。峰值取同一数据两次运行的最大进程树 RSS。原始测量、输入块读取量、源文件和二进制哈希见 [results.json](results.json)，前轮报告保留在 [results_pre_generic_optimization.json](results_pre_generic_optimization.json)。本表使用 GCC 14.2.1 构建原生程序和三个辅助核；前轮使用 GCC 8.5.0，因此收益包含编译器升级，不能全部归因于源码改写。原有 Release 优化开关保持不变。

| 数据 | 前轮冷读 | 本轮冷读，两次 | 中位数缩短 | 峰值 RSS | HQ | weighted precision | micro recall |
|---|---:|---:|---:|---:|---:|---:|---:|
| Marine | 27.54–27.68 s | 25.94 / 26.08 s | 5.79% | 2.19 GiB | 341 | 0.928697 | 0.662280 |
| Plant-associated | 42.55–42.83 s | 42.69 / 42.56 s | 0.15% | 1.86 GiB | 96 | 0.970675 | 0.385499 |
| Strain-madness | 83.69–83.73 s | 81.37 / 81.45 s | 2.75% | 1.03 GiB | 50 | 0.765252 | 0.271950 |

原版冻结二进制也在本轮重新跑了两次冷输入，Marine 为 **22.338 / 22.340 秒**，仍为 286 HQ。增强版中位数 **26.01 秒**，相对前轮缩短 **5.8%**，相对原版仍慢 **16.4%**，约差 3.67 秒。Plant 的 0.15% 差异应视为基本持平；两次重复不足以证明这种微小收益。

本轮没有做到大幅降低计算和内存成本。Marine 累计 CPU 时间为 **731.2–738.0 core-s**，前轮为 755.5–757.0 core-s，仅下降约 2.9%；原版本轮为 410.0–419.6 core-s。Plant / Strain 为 **776.2–797.9 / 1321.9–1326.8 core-s**；Plant CPU 用量还略有上升。三套峰值 RSS 从前轮 **2.10 / 1.83 / 1.02 GiB** 变为 **2.19 / 1.86 / 1.03 GiB**，本轮没有内存峰值下降的证据。

HQ 保持 **341 / 96 / 50**；原版为 **286 / 84 / 33**，已有 MetaCAT v1.0.6 比较值为 **350 / 89 / 42**。Marine 仍需至少增加 10 个 HQ 才能严格超过 MetaCAT。质量口径仍是 gold-bp completeness >90%、purity >95%、bin >=200 kb。

三套 marker、公共参考派生种子、整条/半段组成计数、实际半段 BAM 深度与原始测量逐字节一致。Marine、Strain 的全部原生候选和最终成员表也一致。GCC 14 构建下，Plant 的 `native_power2` 候选发生变化，最终只有 **2 条 contig** 变动：1698 bp 的 `PC2059614` 从 bin 29 变为未分配，12611 bp 的 `PC430228` 从 bin 123 转至 bin 38。HQ 及 HQ genome 数均不变；weighted precision 降低 0.00001079，micro recall 降低 0.00000493。不能把本轮称为三套全文件逐字节无差异。全部变动及重复一致性见 [output-regression.json](validation_generic/output-regression.json)，所有统计模型迭代历史仍一致。

实际块读取量约 **52.08 / 101.84–101.88 / 206.36–206.40 GiB**。每轮在计时前请求移出 assembly/BAM 页缓存，并记录实际块读取；库文件和固定公共 HMM 没有强制做整机冷启动。输入缓存驱逐属于基准准备，不生成任何样本特征；种子、特征、候选等计算均在计时内。

**本轮实现改动**

- BAM 头的短字段读取使用有界缓冲；读完后恢复精确 BGZF 虚拟偏移。字节范围边界使用 `pread` 并行定位，结果仍按原范围顺序合并；探测句柄使用随机读取提示，实际扫描重新打开独立句柄。
- LPA 按当前图的连通分量并行，保持每个分量内部原来的 Gauss–Seidel 节点顺序。没有跨分量边，因此局部更新不依赖其他分量的执行进度。非独立初始标签等情况退回原串行路径。标签访问历史用连续数组保存，仍精确检测任意长度的重复标签循环。
- 原生招募使用普通 C++ 的连续分块点积，替换原先只有 AVX-512 分支加速的实现；按维度的累加顺序不变，不新增指令集专用核。
- 同一次调用中，各候选共享不可变的深度秩向量和范数，每个候选仍重新建立自己的核心统计与招募阈值。这些数组只由本次 BAM 深度产生，进程退出后即消失。
- K-means 合并归属判定与新中心累加的两次遍历，中心在整个归属扫描中保持不变，保留每个中心按原输入行次序累加、重启次数、随机种子及迭代上限。
- Marker 的核苷酸一次解码后供六个阅读框使用。种子、候选区域规则、HMM 的过滤参数与 TC/GA 接受阈值均未调整。
- 原生程序及辅助核使用 GCC 14.2.1，`build.sh` 支持标准 `CXX` 变量。编译器、编译/链接命令、依赖库详见 [build.json](validation_generic/build.json)。编译和依赖安装不属于每个样本的计时，前后口径相同。

采样显示 Marine 的 BAM 冷读阶段约 20 秒，输入盘读吞吐约 2.7 GiB/s，读取结束后仍有图、候选和模型计算。这里保留实际测量，不把磁盘忙碌率解释为已经不存在进一步优化空间。

运行主机为双路 AMD EPYC 7T83（128 个物理核）、251 GiB 内存，同一 NVMe 输入。全部正式性能测量顺序执行，期间没有同时运行本项目的其他计算或大文件哈希；未修改全机设置或他人的进程。

**输入与计时边界**

运行输入只有 assembly、已有 BAM 列表和固定公共 HMM 参考模型。输出目录必须不存在；入口不接受已有的 feature cache、marker 表、候选分区或 gold。每次在新目录重新计算：

1. BAM 深度与真实左右半段深度，一次扫描同时取得全部读段和 MAPQ >=5 的两块信息。
2. 整条及左右半段 contig 的 canonical 4-mer 计数、PCA 与长度噪声模型。
3. marker 筛选索引、assembly 上的候选区域和 HMM 确认结果。
4. 全部十个候选分区、marker 合并、候选选择和最终成员表。

`measure.py` 从子进程启动前计时到其退出，包含 Python 启动、全部中间文件生成、固定 HMM 派生索引的重建、最终输出和运行报告。并行阶段的耗时有重叠，不能相加当作总耗时。reads 比对生成 BAM 的时间不在这个约定的范围内；程序编译和依赖安装也不属于每个样本的运行时间。原版默认也是成员表输出；`--bin-fasta` 导出逐 bin FASTA 的额外工作没有混入任何一方。

这里确实保留了早期用于核验的缓存诊断工具：`verify_cached.py`、`profile_models.py`、`marker_quality_probe.py`，以及名称中带 verification 的历史核验 JSON。这些工具的时间**不是端到端成绩**，其已有样本特征不进入正式入口。约 300 秒的早期数值来自独立阶段与历史 marker 成本的加总，也不作为一条实测端到端基线。

**marker 是什么、如何使用**

marker 是用于估计基因组完整度和混杂程度的单拷贝标志基因。一个 bin 覆盖的 marker 种类越完整，通常越接近完整基因组；同一类 marker 分布在多条 contig 上，则可能提示混入其他基因组。该代理分数用于挑选和合并候选 bin，不能替代 CAMI gold 的独立评估。

本实现使用 MetaCAT 公共参考库中的 131 个 HMM profile，映射到 120 类 marker。每次由这些模型重建短蛋白序列种子，在 assembly 六个阅读框中筛选疑似区域，再由原始 HMM 与其 curated TC/GA 分数阈值确认。完全相同的蛋白片段在同一个 profile 下只搜索一次，结果再展开回所有原区域；不跨样本复用。

筛选包含双种子、距离/对角线约束及 ungapped profile 分数门槛，**属于启发式，可能漏掉远缘同源基因，并不与穷举 HMM 搜索等价**。当前表也把一条 contig 上同一类 marker 的多次命中压成存在/不存在，再跨 contig 统计；因此 marker 污染估计有盲点。三套 CAMI2 的最终质量回归用于检查这一实现，但不能据此保证其他数据上完全无损。

前轮的索引向量化与门槛通过后提前结束扫描，保持既有种子、筛选规则及检测结果不变。公共模型派生的 219,657 个种子文件 SHA-256 仍为 `d7a120bd3b0b7bdba8260813a1d664b37468c13fcb2463683f41ebfb003964ce`，准备阶段由约 1.7 秒降至约 0.44 秒，仍计入每次总耗时。

前轮已将筛选与 HMM 确认接成流水线：64 线程配置下，marker 的 24 个线程预算先分给筛选 8 个、HMM 16 个；筛选结束后 HMM 可使用全部 24 个。候选通过管道传递，正式流程不再落盘 131 个 profile 的候选蛋白 FASTA。完全相同片段的去重仍只发生在当前运行内，所有重复区域在输入结束后统一展开，避免晚到的重复片段漏记结果。

每个 HMM 工作线程复用自己的动态规划缓冲区，每批调用 `Pipeline.clear()` 重置计数、domain 状态和随机种子，再设置当前模型的 TC/GA 分数阈值。筛选规则、序列上下文、HMM 的 F1/F2/F3 过滤参数及最终接受阈值均未收紧。流水线在候选总数尚未知时设 `Z=1`，因此 E-value 与原先按候选数设置时不同；本流程只使用原有的全序列分数阈值 `T`。核对依据为 [PyHMMER Pipeline 文档](https://pyhmmer.readthedocs.io/en/stable/api/plan7/pli.html)及安装版本的 `plan7.pyx`。另对 131 个 profile、22,904 个候选做了分块/Z 值对照，17,168 个有效命中的原始分数一致；完整三套 marker 表也逐字节一致。

FASTA 读取改为 4 MiB 分块解析，并复用筛选线程的工作数组。跨块行、CRLF、空行、长行和末行无换行均有回归测试。`screen_s` 与 `confirm_s` 现在重叠，不能相加；`confirm_tail_s` 表示筛选结束后仍需等待的确认时间。`--serial-hmm` 和 `--fresh-hmm` 仅用于诊断对照，正式入口采用流水线及工作内存复用。

**累计保留的算法与实现改动**

候选池固定为 `baseline`、`recruit_calibrated`、`mixture_preserve`、`merge_marker`、`native_edge80`、`native_edge90`、`native_power2`、`native_split50`、`native_edge80_calibrated`、`native_edge90_calibrated`。三套数据使用相同代码和参数。没有根据数据集名称或 gold 分数切换候选池。

- C++ 在一次调用中共享本次生成的图拓扑，重新计算各配置的边权、LPA、拆分和招募；减少重复输入、建图和进程启动。
- 原生深度阶段提前跳过不会进入任何分箱的 <1000 bp contig；保留所有有效 contig 的原始过滤与计数规则。
- 整条及两半的组成计数在同一 FASTA 遍历中生成，BAM 半段深度也在同一次 BAM 扫描中计算。每半段最低 2500 bp，父 contig 因而至少 5000 bp。
- 原生阶段原子发布本次测量与二进制标签，使统计模型能与后续原生候选并行；没有从上一次运行恢复状态。
- 六轮稀疏混合模型使用融合的 Gaussian 核，消除大型三维临时数组；共享第一轮 E-step 生成招募候选，冻结行不重复查询。未减少既定迭代上限或删除候选。
- 稀疏增量候选选择器替代反复生成大矩阵，已有三套候选上的输出与原选择器逐字节一致。
- 显式设置 FAISS/OpenMP 线程，修复 BLAS 线程限制意外把 FAISS 查询降为单线程的问题。使用被动等待，避免空闲 OpenMP 线程争用 CPU。
- HMM 任务按工作量分块；C++ 筛选器使用独立的 malloc arena 设置，避免小对象分配被 HMM 阶段的内存设置串行化。
- 当前 assembly 的组成 PCA 与 BAM 扫描重叠；后续逐项核对全部名字、长度和长 contig 顺序，不匹配时用本次生成的计数重新计算。转移并释放原始计数的所有权，避免其与 PCA 工作区同时驻留。
- 硬标签校准和软责任参数更新按原有行顺序累加，融合权重和平方；直接构造已排序的 CSR。小型候选行并行排序、去重，使用 int32 ID，保留原重复位置。Gaussian 核使用平台向量 log，并保留 float32 残差/平方与原有归约顺序。
- 原生候选只排序一次完整邻接表，随后按各自阈值筛选；原始 double 边权仅在本次调用中复用，仍逐配置应用原有界、阈值、幂次和 float 转换。
- Fisher CDF 仅在保守概率界保证 double 结果已经舍入为 1 时提前返回；上尾模式不使用该近似区间判断，原本已下溢为 0 的递推可直接结束。独立数值测试覆盖边界及随机输入，保持原结果。
- 统计模型每轮接用本次已完成任务释放的线程预算，最多 32 个。Marker 完成且组成预处理结束后，原生建图可使用 56 线程；其候选与最后 refine 限制为 16，给模型留出预算。

64 线程请求下，初始 BAM 32、marker 24、组成计数 8。组成预处理结束且 marker 子进程退出后，才通过新输出目录内的 `native-thread-budget.txt` 发布 56 的建图预算；该文件只有线程数，不包含任何样本特征或先验结果，创建和更新都在计时内。原生阶段在安全边界读取预算，候选/最后 refine 最多 16，主模型最多 32、独立校准 8。实际原生阶段线程数和每轮模型线程数写入 `run.json`。

RabbitBin 内部仍会短暂重叠 FASTA 与 BAM 任务，因此线程请求不是操作系统强制的活动线程上限；原版也存在内部重叠。报告同时记录 CPU 秒数。所有预算规则依据本次任务完成状态，不读取数据集名称、冷热标记或历史结果。

部分等价性有明确边界：融合 Gaussian 核与原 NumPy 表达式的测试逐元素相等；FAISS 的直接距离路径与旧 BLAS 路径在浮点近邻并列时可能不同，旧候选诊断中 Strain 的混合分区曾有 1 条 contig 差异。完整新流程以独立质量评估与最终成员哈希为验收依据，不能笼统声称所有实现变化均数学等价。

**缓存与可复现运行**

冷输入测试用 `POSIX_FADV_DONTNEED` 请求逐文件移出 assembly/BAM 的系统页缓存，操作发生在计时前；不清理整台机器的缓存。其效果还通过实际块读取量检查。热输入测试紧接冷测试运行，仍重新计算所有中间结果。公共模型和软件库未专门移出页缓存。两种条件分开报告，不把热输入的增强方案与冷输入的原版计算加速比。

依赖锁定在 [requirements.txt](requirements.txt)。固定参考库当前从兄弟目录 `../MetaCAT/MetaCAT/markers.gz` 与 `marker.py` 读取，二者 SHA-256 写入每次 `run.json`；它们不是目标样本的检测结果。原生程序使用当前仓库的 `build/src/rabbitbin`；辅助程序由以下命令构建。

```bash
# 本机用于复现实测的编译器；其他机器替换为所安装的 GCC 14 路径。
rb_cc=/opt/rh/gcc-toolset-14/root/usr/bin/gcc
rb_cxx=/opt/rh/gcc-toolset-14/root/usr/bin/g++
cmake -S . -B build -DCMAKE_C_COMPILER="$rb_cc" -DCMAKE_CXX_COMPILER="$rb_cxx" \
  -DRABBITBIN_ENABLE_MAP=OFF -DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags
cmake --build build -j 8
CXX="$rb_cxx" bash experiments/performance_20261031/build.sh
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/measure.py --output /new/path/measurement.json \
  --evict-inputs /path/assembly.fasta /path/bam.list -- \
  experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/run_pipeline.py \
  --assembly /path/assembly.fasta --bam-list /path/bam.list \
  --output /new/path/run --threads 64
```

`/new/path/run` 必须不存在。最终结果是 `final.members.tsv`；`run.json` 包含所有子命令、环境参数、源文件/二进制/参考模型哈希、阶段时间和成员表哈希。实验入口目前保留中间文件供审计，不能把这一版本描述为最小磁盘占用的交付版。

[benchmark.py](benchmark.py) 默认只执行冷输入测试；`--repeats 2` 重复两次，每次驱逐输入页缓存并使用新目录。计时运行结束后才读 gold 评估。`--cache-modes cold warm` 可追加非验收用的重跑诊断。数据集名称只用于外部驱动选择路径，算法入口不接收数据集名称。

```bash
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/benchmark.py \
  --output /new/path/benchmark --threads 64 --repeats 2
```

每次外层测量记录总 wall time、累计 CPU 时间和同时存活进程 RSS 之和。RSS 每约 50 毫秒采样，实际采样间隔还包括进程树枚举时间；它可能重复统计共享页面，也可能漏掉极短峰值，不等同于单个子进程的 `ru_maxrss`。完整阶段日志和原始测量保存在报告指向的外部结果目录。

**验证与文件读取审计**

本轮最终版本通过 **20 项 CTest、10 项 Python 测试**，日志在 [validation_generic](validation_generic)。新增/扩展测试覆盖 BGZF 跨块与跨缓冲读取、跳过与精确偏移恢复、分片边界探测、分块点积与串行累加一致、长标签循环历史、48 组随机图/评分规则的串行与分量并行对照，以及六阅读框、大小写和歧义碱基。候选共享与独立重算、BAM 深度和半段覆盖等原有回归均通过。

已有输出目录会在启动计算前被拒绝；本轮验证最终成员表的哈希与 mtime 均未变化。每套两次正式输出相同。所有最终测量来自同一组源文件与二进制哈希；GCC 14 与前轮的逐文件差异如上披露。

另执行了 `strace -f -e trace=open,openat` 的完整 Marine 运行，确认打开本次 assembly、BAM 列表和全部 10 个 BAM；外部 marker 输入为公共 `markers.gz` 与 `marker.py`。没有读取旧运行结果、历史样本特征、额外样本输入或 gold。完整命令、读取路径与源码哈希见 [input_audit.json](input_audit.json)。审计成员表也与正式 Marine 输出一致；审计是诊断运行，其耗时不进入性能表。

本轮试验均保存在 `generic_optimization/`。`baseline_io`、`buffered_dots`、`compact_history`、`parallel_boundaries`、`components`、`shared_profiles`、`blas`、`gcc14` 为中间版本；正式表只使用 `final`。种子存在位图没有明确收益，已删除；FAISS BLAS 路径 Marine 为 27.999 秒且改变结果（342 HQ），速度更慢，已恢复直接距离路径；libdeflate 1.26 的独立解码诊断仅约 1% 收益，未更换依赖。独立模块诊断不充当完整冷读成绩。

前轮 `cold_optimization/`、更早的 `hmm_optimization/` 及其报告完整保留。既不挑选不同实现的最快值拼表，也不把单模块时间、审计时间或热读时间替代本表的完整冷读结果。
