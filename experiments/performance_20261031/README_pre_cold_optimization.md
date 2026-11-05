**从 assembly + 已有 BAM 到最终成员表的统一方案，2026-10-31。**

本目录实现上一轮十候选方案的端到端运行与性能优化。正式入口是 [run_pipeline.py](run_pipeline.py)，原来的 `rabbitbin bin` 默认算法没有被替换。质量门槛仍为 gold-bp completeness >90%、purity >95%，输出 bin >=200 kb。Marine 超过 MetaCAT 的目标尚未达到。

**HMM 流水线与内存复用后的完整复测**

下表使用同一代码、同一参数和 64 线程请求。结果来自 `hmm_optimization/final_dynamic` 的三套冷/热运行与 `hmm_optimization/verified_dynamic` 的 Marine 复测；每次输出目录全新。时间为整个进程树运行至退出的 wall time，峰值为该数据全部这些复测中的最大进程树 RSS。结果根目录为 `/home/bigssd/zt/runs/rabbitbin_performance_20261031/`。原始测量、源文件哈希、逐轮线程数与质量回归见 [results.json](results.json)。上轮结果完整保留在 [results_pre_hmm_stream.json](results_pre_hmm_stream.json)。

| 数据 | 冷输入总时间 | 紧接重跑总时间 | 峰值 RSS | HQ | weighted precision | micro recall |
|---|---:|---:|---:|---:|---:|---:|
| Marine，冷/热各 2 次 | 28.84–29.16 s | 18.90–19.00 s | 2.63 GiB | 341 | 0.928697 | 0.662280 |
| Plant-associated | 45.64 s | 26.69 s | 1.86 GiB | 96 | 0.970686 | 0.385504 |
| Strain-madness | 84.26 s | 88.89 s | 0.98 GiB | 50 | 0.765252 | 0.271950 |

三套的 marker 表、固定参考派生种子、整条/半段组成特征与最终成员表，均与上轮结果逐字节一致。HQ 为原版 **286/84/33 → 当前 341/96/50**；已有 MetaCAT v1.0.6 比较值为 **350/89/42**。Marine 严格超过 MetaCAT 仍需至少增加 10 个 HQ。

Marine 的完整 marker 阶段从上轮约 **21–22 秒降到 16.26–16.52 秒**。整条热读从 **22.50–22.56 秒降到 18.90–19.00 秒**，峰值 RSS 从 **3.56 GiB 降到 2.63 GiB**；冷读从 **29.38–29.70 秒降到 28.84–29.16 秒**。冷读改善较小，当前耗时主要由 BAM 扫描和后续分箱计算决定。

单独控制 HMM 工作内存复用开关的对照中，marker 峰值 RSS 为 **2225.76 → 866.58 MiB**（约下降 61%），wall time 均约 **15.93 秒**，检测表完全一致。这组是仅 marker 阶段的对照，包含每次索引构建和现场检测，不能代替上面的完整流程时间；它也说明工作内存复用主要节省内存，而整体提速主要来自阶段重叠、解析和线程调度。

Plant 的前后冷/重跑时间为 **44.97/26.80 → 45.64/26.69 秒**。Strain 为 **85.77/84.21 → 84.26/88.89 秒**，未实现每个运行条件都加速。Strain 此次较慢的重跑中，BAM 扫描与上轮相近，统计校准累计耗时约 7.17 秒，上轮约 1 秒量级；该波动保留在表内，尚未确定底层原因。

“紧接重跑”并不保证输入全在内存：主批次实际块读取量按 Marine/Plant/Strain 顺序，冷输入约 **52.08 / 101.89 / 207.28 GiB**，重跑约 **0.00 / 14.59 / 204.28 GiB**。Strain 大部分数据仍需读盘。对应 CPU 时间为冷输入 **766.78 / 802.20 / 1368.74 core-s**、重跑 **757.16 / 784.52 / 1393.45 core-s**。累计 CPU 成本与上轮接近，不能将 wall time 和内存改善解释为计算总量大幅下降。

Marine 原版以同一输入、64 线程、相同输出模式测得冷输入 **22.23 秒**、完全热输入 **7.85 秒**，峰值分别 **1.52 / 1.45 GiB**。本轮两次 Marine 冷读均低于 30 秒，但**尚未接近原版的同条件耗时**；不能把增强方案热读约 19 秒与原版冷读约 22 秒直接比较。

运行主机为双路 AMD EPYC 7T83（128 个物理核）、251 GiB 内存，输入位于同一 NVMe。正式复测期间没有同时运行本项目的其他计算任务。操作系统和他人的既有进程未被修改或终止。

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
- 统计模型每轮根据本次 marker/原生子任务是否退出，接用已释放的线程预算，最多 32 个；候选数量、六轮迭代上限及计算公式不变。

64 线程请求下，初始阶段分配 BAM 32、marker 24、组成计数 8；模型初始 16、校准 8、原生候选最多 16。主模型按上述完成状态增至 24 或 32；实际每轮线程数记录在 `details.mixture_preserve.threads_by_iteration`，`model_threads`/`faiss_threads` 字段表示初始设置。线程调整不依赖数据集名称、冷热缓存标记或历史结果。RabbitBin 内部还会短暂重叠 FASTA 与深度任务，原生最后一次 refine 也恢复 BAM 线程设置；这不是操作系统强制的 64 个活动线程上限。原版同样存在内部重叠。报告同时记录 CPU 秒数，不把线程参数当成实际资源用量。

部分等价性有明确边界：融合 Gaussian 核与原 NumPy 表达式的测试逐元素相等；FAISS 的直接距离路径与旧 BLAS 路径在浮点近邻并列时可能不同，旧候选诊断中 Strain 的混合分区曾有 1 条 contig 差异。完整新流程以独立质量评估与最终成员哈希为验收依据，不能笼统声称所有实现变化均数学等价。

**缓存与可复现运行**

冷输入测试用 `POSIX_FADV_DONTNEED` 请求逐文件移出 assembly/BAM 的系统页缓存，操作发生在计时前；不清理整台机器的缓存。其效果还通过实际块读取量检查。热输入测试紧接冷测试运行，仍重新计算所有中间结果。公共模型和软件库未专门移出页缓存。两种条件分开报告，不把热输入的增强方案与冷输入的原版计算加速比。

依赖锁定在 [requirements.txt](requirements.txt)。固定参考库当前从兄弟目录 `../MetaCAT/MetaCAT/markers.gz` 与 `marker.py` 读取，二者 SHA-256 写入每次 `run.json`；它们不是目标样本的检测结果。原生程序使用当前仓库的 `build/src/rabbitbin`；辅助程序由以下命令构建。

```bash
bash experiments/performance_20261031/build.sh
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/measure.py --output /new/path/measurement.json -- \
  experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/run_pipeline.py \
  --assembly /path/assembly.fasta --bam-list /path/bam.list \
  --output /new/path/run --threads 64
```

`/new/path/run` 必须不存在。最终结果是 `final.members.tsv`；`run.json` 包含所有子命令、环境参数、源文件/二进制/参考模型哈希、阶段时间和成员表哈希。实验入口目前保留中间文件供审计，不能把这一版本描述为最小磁盘占用的交付版。

[benchmark.py](benchmark.py) 顺序执行三套数据的冷/热测试，每次使用新目录，两个计时运行结束后才读 gold 评估。数据集名称只用于该外部驱动选择文件路径，算法入口不接收数据集名称。

```bash
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/benchmark.py \
  --output /new/path/benchmark --threads 64
```

每次外层测量记录总 wall time、累计 CPU 时间和同时存活进程 RSS 之和。RSS 每约 50 毫秒采样，实际采样间隔还包括进程树枚举时间；它可能重复统计共享页面，也可能漏掉极短峰值，不等同于单个子进程的 `ru_maxrss`。完整阶段日志和原始测量保存在报告指向的外部结果目录。

**验证与文件读取审计**

原生分箱模块本轮未修改，沿用先前已通过的 **16 项 CTest**。本轮另通过 **6 项 Python 测试**，包含已有四项数值核测试、新增的分块 FASTA 边界测试，以及串行新建 HMM 与流水线复用 HMM 的重复蛋白/正反链检测对照。已有输出目录拒绝策略保持不变。三套 marker 表、种子文件、整条/半段组成特征及最终成员表的优化前后哈希比较记录在 `results.json`。

还执行了一次 `strace -f -e trace=open,openat` 的完整 Marine 运行，观察所有子进程的文件打开操作。确认 assembly、BAM 列表与全部 10 个 BAM 实际被打开；外部 marker 输入只有公共 `markers.gz` 与 `marker.py`；没有打开旧 runs、历史 benchmark、feature cache、model_inputs 或 gold 文件。实际读取路径、完整审计命令、原始 trace 路径与最终成员哈希见 [input_audit.json](input_audit.json)。审计运行的输出也与正式复测逐字节一致；受追踪开销影响，其耗时不混入性能表。

本轮试跑与最终冻结复测分开保留在 `hmm_optimization/` 下。最早流水线试跑曾因 PCA 耗时异常达到冷读 33.68 秒；只完成 HMM 改造而未重分配模型线程时，冷读重复测量为 29.75/30.04 秒。种子存在位图/另一种滚动编码未取得收益，已撤回；关闭 NumPy 大页提示的诊断也未采用。表格使用最终同一版本的完整复测，不混入单阶段微基准或只选最快一次。
