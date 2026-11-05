**2026-11-03：在 marker 结果不变的前提下，压缩倒排索引并减少 HMM 的无用计算。**

正式入口是 [run_pipeline.py](run_pipeline.py)。本轮保留全部样本处理、十个候选、六轮模型迭代和接受阈值。三套 CAMI2 的 marker、最终成员表和已检查的输入特征/原生候选均与上轮最终版本逐字节一致。Marine 的完整冷读仍约 **26.01 秒**，没有追平原版；Marine HQ 也仍低于 MetaCAT。

**同一最终版本，三套各两次完整冷读**

| 数据 | 完整 wall time，两次 | 累计 CPU 时间，两次 | 两次最大进程树 RSS | HQ |
|---|---:|---:|---:|---:|
| Marine | 26.014 / 26.001 s | 714.306 / 701.007 core-s | 2.172 GiB | 341 |
| Plant-associated | 42.562 / 42.174 s | 764.356 / 743.013 core-s | 1.884 GiB | 96 |
| Strain-madness | 82.112 / 81.454 s | 1307.348 / 1306.958 core-s | 1.017 GiB | 50 |

完整测量及源文件、二进制哈希见 [results.json](results.json)。正式成绩全部来自 `marker_exact/final`，不混入其他试验的最快值。每次使用新输出目录，在计时前对 assembly 与全部 BAM 请求 `POSIX_FADV_DONTNEED`，实际块读取约 **52.08 / 101.84 / 206.48 GiB**。库文件和固定公共 HMM 未强制移出页缓存；这不是整机冷启动。两次重复不足以证明很小的性能差异。

本轮先用未修改的上轮版本重新跑 Marine 冷输入，得到 **26.226 / 26.268 秒**；最终版为 **26.014 / 26.001 秒**，中位数差 **0.91%**，总耗时基本持平。相较本轮重跑原版的 **22.433 / 22.289 秒**，仍慢 **16.3%**。不能将 marker 模块的缩短当作整条流程的加速。

本轮 Marine marker 阶段由 **16.330 / 17.030 秒**变为 **13.850 / 14.250 秒**；该阶段累计 CPU 由 **286.820 / 294.520 core-s**变为 **243.760 / 251.240 core-s**，均值下降 **14.9%**。整条流程 CPU 均值下降 **4.4%**。整条流程峰值内存没有明确下降。Marker 已先于约 20 秒的 BAM 扫描结束，因此继续降低它的计算量，并不自动缩短后续图、候选和模型所在的完成路径。

HQ 保持 **341 / 96 / 50**；原版为 286 / 84 / 33，已有 MetaCAT v1.0.6 比较值为 350 / 89 / 42。质量口径仍是 gold-bp completeness >90%、purity >95%、bin >=200 kb，precision/recall 与上轮最终版本一致。本轮没有更换编译器来引入新的数值差异；上轮 GCC 8 → GCC 14 的两条 Plant contig 变化保留在[上轮报告](README_pre_marker_20261103.md)。

**大矩阵与倒排索引分别怎么处理**

1. **种子查询使用精确的压缩倒排索引。** 原本已经存在“5-aa 种子 → profile/位置列表”的倒排关系，但字典为全部 3,200,000 个可能的种子保存 offset。现在按 64 个 key 一组保存存在位图与紧凑字典起点，通过位图 rank 找到条目；单命中直接内联 profile/位置，多命中才查连续 posting list。固定公共参考的 219,657 个种子覆盖 150,279 个不同 key，其中 117,164 个是单命中。索引与 posting list 从 **14,557,260 字节**降到 **2,076,008 字节**，减少 **85.7%**。这只是该结构的内存，不是整个 HMM 或整条流程的内存。查询没有 Bloom 假阳性、不丢命中、保留原顺序。源码：[marker_seed_index.h](marker_seed_index.h)。
2. **HMM 的动态规划矩阵不按种子命中裁剪。** 矩阵保存各序列位置与模型状态的概率，Forward 会汇总不同路径；“没有种子命中”不能证明概率为零。按种子命中位置直接做稀疏化会改变分数，不能用于本轮的原 marker 结果不变要求。
3. **有条件地改用滚动行。** 当某个 domain 的 null2 偏差校正已经由原有随机采样阶段算完，且只需要序列分数时，调用上游已有的线性空间 Forward/Backward 引擎，保留全部特殊状态和缩放因子，逐项保留原后验解码的溢出检查，不生成后续无人使用的完整后验矩阵。需要期望法 null2 的 domain 仍走完整矩阵。这减少内存读写，不删除概率路径。上游其他步骤仍可能持有完整工作区，不能据此宣称整个 marker 模块已变成线性内存。
4. **只省掉未使用的比对展示。** Marker 入口只读取 target 名称、序列分数和 reported 标志，不使用 Optimal Accuracy 路径、比对坐标或展示对象；这部分不再生成。domain 发现、随机数/采样、null2、原过滤器和接受阈值仍在。DNA long-target 路径仍保留比对，因为它依赖比对坐标。补丁：[hmm_scores.patch](hmm_scores.patch)。

`hmm_backend.py` 只暴露 `(name, score, reported)`，不向外暴露缺少 alignment 的 TopHits。开关是线程局部的，调用结束恢复旧值；普通 HMMER 搜索仍走完整路径。正式入口不导出逐 domain 比对。`--full-hmm-alignments` 可诊断性恢复完整 HMM 路径。

筛选器还把核苷酸和翻译后的氨基酸保持为数字编码，仅将最终候选转成字符串。种子查询分为每线程最多 1024 个 key 的有界批次，与依赖顺序的 anchor 更新分开；anchor 状态跨批保留。profile 的 anchor/状态放在连续记录中，避免多数组散读及每个 ORF 的无用清零。没有调整候选上下文、种子规则、profile gate 或最短 ORF/contig 限制。源码：[marker_seed.cpp](marker_seed.cpp)。

本轮变化位于性能实验入口。主 RabbitBin 的 C++ 源码没有在本轮再次改动。没有新增根据数据集名称、gold、CPU 型号或 ISA 选择算法的分支；HMM 补丁修改的是通用 C 控制流程，平台核沿用上游。辅助 C++ 沿用之前的编译选项，包括 `-march=native`，并未以新指令集专用核取得本轮收益。

**构建与计时边界**

新增 HMM 库由 [build_hmm_backend.py](build_hmm_backend.py) 从固定 PyHMMER 0.12.3 源码归档构建，SHA-256 为 `0a4b2f5d8c6c106fce8eb77603387aff94ad8ff8ff1c8094f30fb18cb7694d6e`。构建校验源码哈希、应用版本化补丁；源码、补丁、编译器、选项和库哈希写入 `bin/hmm/manifest.json`。它只编译程序，不读取 assembly、BAM 或公共 HMM 模型。已有 venv 中的库未被替换；入口在导入 PyHMMER 前加载项目自己的库并核验绑定地址，版本不符时拒绝运行。编译使用 GCC 14.2.1，HMM C flags 为 `-O3 -DNDEBUG -ffp-contract=off`，不为新库增加本机 ISA 参数。

每次正式测量仍从 assembly + 已有 BAM 开始；公共 HMM 派生种子和索引、整条/半段组成、PCA、BAM 深度、marker 确认、全部候选和最终成员表均在计时内重算。没有把一次性样本文件预生成后扣掉耗时。程序编译和依赖安装不计入单样本耗时，与此前一致；reads 比对生成已有 BAM 也不在约定的范围内。并行阶段有重叠，不能将阶段耗时相加代替完整 wall time。

正式入口不接受已有样本特征、marker 或候选结果，输出目录必须不存在。固定公共参考仍是兄弟 MetaCAT 目录的 `markers.gz` 与 `marker.py`，哈希写入每次报告。`seed_markers.py` 保留接受种子文件的独立诊断接口，完整运行入口不传入已有种子；缓存诊断脚本的耗时不用于性能成绩。后续顺序对照的独立原始分数/候选检查会读取冻结诊断候选或种子，明确不属于正式冷读运行。

64 线程请求下仍使用原有预算：初始 BAM 32、marker 24、组成计数 8；marker 内部筛选 8，HMM 从 16 扩至 24。任务结束后释放的预算按本次状态交给后续阶段。没有按数据集调配线程。完整十个候选仍为 `baseline`、`recruit_calibrated`、`mixture_preserve`、`merge_marker`、`native_edge80`、`native_edge90`、`native_power2`、`native_split50`、`native_edge80_calibrated`、`native_edge90_calibrated`。

```bash
rb_cc=/opt/rh/gcc-toolset-14/root/usr/bin/gcc
rb_cxx=/opt/rh/gcc-toolset-14/root/usr/bin/g++
cmake -S . -B build -DCMAKE_C_COMPILER="$rb_cc" -DCMAKE_CXX_COMPILER="$rb_cxx" \
  -DRABBITBIN_ENABLE_MAP=OFF -DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags
cmake --build build -j 8
CC="$rb_cc" CXX="$rb_cxx" bash experiments/performance_20261031/build.sh
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/measure.py --output /new/path/measurement.json \
  --evict-inputs /path/assembly.fasta /path/bam.list -- \
  experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/run_pipeline.py \
  --assembly /path/assembly.fasta --bam-list /path/bam.list \
  --output /new/path/run --threads 64
```

两次三套验收使用：

```bash
experiments/performance_20261031/venv/bin/python \
  experiments/performance_20261031/benchmark.py \
  --output /new/path/benchmark --threads 64 --repeats 2
```

依赖见 [requirements.txt](requirements.txt)。原生程序为当前 `build/src/rabbitbin`；原版对照是冻结的 `experiments/architecture_search_20261030/bin/rabbitbin-baseline`。本轮顺序执行全部性能测试，未同时运行其他项目计算或大文件核对。RSS 是每约 50 ms 对存活进程树采样求和，可能重复统计共享页，也可能漏掉短峰值；不等于单个子进程的 `ru_maxrss`。机器信息与实际采样记录在 results.json。

**验证与未采用的试验**

- **12 项 Python 回归通过**，见 [测试日志](validation_marker/python-tests.log)。覆盖完整 3,200,000-key 空间的精确索引、多命中与边界、六阅读框/大小写/歧义碱基、流式和串行 HMM 一致，以及多线程评分开关的隔离/恢复与普通比对路径。上轮 20 项原生 CTest 的结果保留在 `validation_generic`；本轮原生源文件未改动，没有将旧测试冒充新测试。
- Marine 的 **73,914 个去重候选、131 个模型、43,916 个命中**，与未修改的 PyHMMER 0.12.3 对照，`score`、`pre_score`、`sum_score`、`reported`、`included` 全部一致。见 [原始分数核对](validation_marker/raw-score-regression.json)。这比只比较整数化后阈值更严格，但不是对所有未来输入的穷尽证明。
- 三套新旧筛选器输出的完整候选流与名字映射逐字节一致，见 [候选核对](validation_marker/candidate-regression.json)。三套各两次最终 marker、成员表、特征/原生候选和模型迭代历史核对见 [完整输出核对](validation_marker/output-regression.json)。
- 再跑完整 Marine 的 `strace -f -e trace=open,openat` 读取审计，见 [input_audit.json](input_audit.json)：读取当前 assembly、BAM 列表与全部 10 个 BAM、固定公共 HMM，以及项目内的新 HMM 库；没有读取旧运行结果、历史样本特征或 gold。审计耗时不进入性能表。已有输出目录的拒绝检查见 `validation_marker/existing-output.log`。
- 试过减少 HMM 分块工作量、将 marker 线程改为 16/18、频繁释放过大的 HMM 工作区、缓存 null2 路径统计；没有取得明确整体收益。释放工作区反而增大 RSS，已撤回。一个 ISA 特定 null2 改写只留作诊断，未采用。所有中间结果在 `marker_exact` 下归档，不挑选其最快值拼表。

早期通用优化、质量变化及未采用方案见[上轮完整报告](README_pre_marker_20261103.md)和[上轮原始测量](results_pre_marker_20261103.json)。PyHMMER 的序列分数阈值与 E-value 控制接口可核对[官方 Pipeline 文档](https://pyhmmer.readthedocs.io/en/stable/api/plan7/pli.html)；本轮涉及原生矩阵的判断依据是固定版本源代码及补丁中的路径依赖。
