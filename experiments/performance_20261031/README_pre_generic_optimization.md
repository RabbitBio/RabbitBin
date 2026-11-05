**从 assembly + 已有 BAM 到最终成员表的统一方案，2026-10-31。**

正式入口是 [run_pipeline.py](run_pipeline.py)。主验收口径是 **冷输入的完整 wall time**，每次重新计算全部样本特征、marker、候选与最终成员表。原来的 `rabbitbin bin` 默认算法没有被替换；其 Fisher CDF 实现增加了保持舍入结果的提前返回。质量仍以 gold-bp completeness >90%、purity >95%、bin >=200 kb 为准。Marine 超过 MetaCAT 的目标尚未达到。

**冷输入复测：最终同一版本，每套两次**

下表列入 `cold_optimization/final_owned_composition` 的全部六次运行，64 线程请求，输出目录每次全新。时间包括进程启动至退出、固定 HMM 派生种子的重建及所有中间文件的生成。峰值是本次两次运行中最大的进程树 RSS。原始测量、源文件/二进制哈希、逐轮线程数和逐字节回归见 [results.json](results.json)。上轮冷/热结果原样保留在 [results_pre_cold_optimization.json](results_pre_cold_optimization.json)。

| 数据 | 上轮冷输入 | 本轮冷输入，两次 | 本轮峰值 RSS | HQ | weighted precision | micro recall |
|---|---:|---:|---:|---:|---:|---:|
| Marine | 28.84–29.16 s | 27.54–27.68 s | 2.10 GiB | 341 | 0.928697 | 0.662280 |
| Plant-associated | 45.64 s | 42.55–42.83 s | 1.83 GiB | 96 | 0.970686 | 0.385504 |
| Strain-madness | 84.26 s | 83.69–83.73 s | 1.02 GiB | 50 | 0.765252 | 0.271950 |

原版冻结二进制也在本轮重新从冷输入跑了两次，Marine 为 **22.20–22.37 秒**，成员表保持原版的 286 HQ。增强方案按两次均值/中位数计算仍慢 **23.9%**。上一版 28.84–29.16 秒相对原版约 22.23 秒，确实慢约 30%。本轮有所缩短，**尚未达到原版约 22 秒**，不能用热读成绩替代这个差距。

三套 marker 表、固定参考派生种子、整条/半段组成计数、实际半段 BAM 深度、原始测量、全部原生候选标签及最终成员表均与上轮逐字节一致。HQ 保持 **341/96/50**；原版为 **286/84/33**，已有 MetaCAT v1.0.6 比较值为 **350/89/42**。Marine 仍需至少增加 10 个 HQ 才能严格超过 MetaCAT。

累计 CPU 时间按 Marine/Plant/Strain 顺序为 **755.5–757.0 / 771.9–773.8 / 1361.6–1365.6 core-s**；原版 Marine 为 **415.5–416.5 core-s**。CPU 总量仍明显高于原版，不能把阶段重叠带来的 wall time 改善称为计算成本已经大幅下降。上轮冷输入峰值 RSS 为 **2.18 / 1.84 / 0.97 GiB**；以本表的冷输入峰值比较，不再拿上轮热输入峰值充当冷输入基线。

实际块读取量分别约 **52.08 / 101.84 / 206.61 GiB**，记录在每次测量中。每轮先请求移出 assembly/BAM 页缓存；软件库和固定公共模型没有强制做系统冷启动。这属于输入冷读测试，不能表述为整机断电后的冷启动。

本轮重点减少 BAM 结束后的计算：组成 PCA 在当前 BAM 扫描期间完成；硬/软责任矩、候选 ID 合并和 Gaussian 打分使用融合核；原生候选共享本次边权与排序；已结束任务的线程预算交给后续阶段。原始组成计数在进入 PCA 工作区前释放。统计进程关闭 NumPy 主动大页提示以减轻大型临时数组分配的长停顿，未修改全机设置。Marker/HMM 检测规则本轮没有改变，其约 16 秒工作通常已被 Marine 冷读的 BAM 扫描覆盖。

运行主机为双路 AMD EPYC 7T83（128 个物理核）、251 GiB 内存，同一 NVMe 输入。所有完整性能测量顺序执行，期间没有同时运行本项目的其他计算/大文件哈希任务；他人的进程和系统参数未被修改。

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

最近的索引向量化与门槛通过后提前结束扫描，保持既有种子、筛选规则及检测结果不变。公共模型派生的 219,657 个种子文件 SHA-256 仍为 `d7a120bd3b0b7bdba8260813a1d664b37468c13fcb2463683f41ebfb003964ce`，准备阶段由约 1.7 秒降至约 0.44 秒，仍计入每次总耗时。

本轮将筛选与 HMM 确认接成流水线：64 线程配置下，marker 的 24 个线程预算先分给筛选 8 个、HMM 16 个；筛选结束后 HMM 可使用全部 24 个。候选通过管道传递，正式流程不再落盘 131 个 profile 的候选蛋白 FASTA。完全相同片段的去重仍只发生在当前运行内，所有重复区域在输入结束后统一展开，避免晚到的重复片段漏记结果。

每个 HMM 工作线程复用自己的动态规划缓冲区，每批调用 `Pipeline.clear()` 重置计数、domain 状态和随机种子，再设置当前模型的 TC/GA 分数阈值。筛选规则、序列上下文、HMM 的 F1/F2/F3 过滤参数及最终接受阈值均未收紧。流水线在候选总数尚未知时设 `Z=1`，因此 E-value 与原先按候选数设置时不同；本流程只使用原有的全序列分数阈值 `T`。核对依据为 [PyHMMER Pipeline 文档](https://pyhmmer.readthedocs.io/en/stable/api/plan7/pli.html)及安装版本的 `plan7.pyx`。另对 131 个 profile、22,904 个候选做了分块/Z 值对照，17,168 个有效命中的原始分数一致；完整三套 marker 表也逐字节一致。

FASTA 读取改为 4 MiB 分块解析，并复用筛选线程的工作数组。跨块行、CRLF、空行、长行和末行无换行均有回归测试。`screen_s` 与 `confirm_s` 现在重叠，不能相加；`confirm_tail_s` 表示筛选结束后仍需等待的确认时间。`--serial-hmm` 和 `--fresh-hmm` 仅用于诊断对照，正式入口采用流水线及工作内存复用。

**保留的算法与主要实现改动**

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
bash experiments/performance_20261031/build.sh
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

本轮通过 **17 项 CTest 和 10 项 Python 测试**。新增/扩展验证覆盖 Fisher CDF 的边界和随机输入、线程预算上限与候选一致性、组成提前计算及顺序不匹配回退、硬/软责任矩逐元素相等、候选去重位置与模型输出一致性。原有 HMM/FASTA 边界测试仍通过。已有输出目录仍会被拒绝，不允许读取上次结果继续跑。三套全部最终复测的输入派生文件和成员表哈希对照保存在 `results.json`。

还执行了一次 `strace -f -e trace=open,openat` 的完整 Marine 运行，观察所有子进程的文件打开操作。确认 assembly、BAM 列表与全部 10 个 BAM 实际被打开；外部 marker 输入只有公共 `markers.gz` 与 `marker.py`；没有打开旧 runs、历史 benchmark、feature cache、model_inputs 或 gold 文件。实际读取路径、完整审计命令、原始 trace 路径与最终成员哈希见 [input_audit.json](input_audit.json)。审计运行的输出也与正式复测逐字节一致；受追踪开销影响，其耗时不混入性能表。

本轮所有试跑保留在 `cold_optimization/`：早期仍出现过 32.23 秒的 Marine 和 89.76 秒的 Strain 停顿，均未隐藏。强制关闭统计进程全部 THP、分片倍率 8、额外 LPA 标签保留捷径、KD-tree 查询均做过诊断；最终没有采用这些组合。当前采用 NumPy 大页提示关闭、分片倍率 24。KD-tree 和 LPA 的模块诊断明确不作为完整流程成绩。

最终六次复测位于 `cold_optimization/final_owned_composition`；`final` 是释放原始组成计数之前的上一轮完整复测。两者不混用时间或内存峰值。旧 HMM 流水线优化过程及冷/热测量保留在 `hmm_optimization/` 和前序报告中。每个最终结果都由源文件/二进制哈希约束，表格不从不同实现或不同数据集配置中拼接最好值。
