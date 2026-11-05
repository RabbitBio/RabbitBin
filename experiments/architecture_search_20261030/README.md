**2026-11-03 marker 数据结构优化更新：** 精确种子索引从 14.56 MB 压到 2.08 MB，HMM 省去未使用的比对展示，并对已完成 null2 的 domain 使用滚动状态。三套各两次完整冷读为 Marine **26.014 / 26.001 秒**、Plant **42.562 / 42.174 秒**、Strain **82.112 / 81.454 秒**；marker、最终成员表及已检查特征/候选均与上轮最终版本逐字节一致，HQ 仍为 **341/96/50**。Marine marker 累计 CPU 降低约 14.9%，但总时间仍约 26.01 秒，未追平原版，峰值内存未明显下降，Marine HQ 仍低于 MetaCAT 350。全部样本计算和种子/索引生成包含在计时内。详见[性能报告](../performance_20261031/README.md)。

**执行结论，2026-10-31：尚未达到用户验收目标。**

**2026-10-31 通用性能优化更新：** 固定版本每套冷读两次，Marine **25.94–26.08 秒**、Plant **42.56–42.69 秒**、Strain **81.37–81.45 秒**，HQ 保持 **341/96/50**。采用通用源码优化及 GCC 14.2.1，未按数据集或 CPU 型号分支。Marine 比前轮缩短约 5.8%，仍比本轮原版约 **22.34 秒**慢 **16.4%**；内存峰值没有下降，计算成本未大幅降低。三套输入派生特征及 marker 一致；Plant 的 native_power2 候选和最终 2 条 contig 发生变化，HQ 不变，precision/recall 有微小下降。Marine HQ 仍低于 MetaCAT 350。完整样本计算包含在计时内。详见[性能报告](../performance_20261031/README.md)。下文保留历史架构消融及其计时限制。

已实现并完成 **80 个改动配置 × 3 套 CAMI2**，另重跑当前源码基线，共 243 条质量结果。最接近逐套 HQ 目标的统一配置是 `ensemble_multiresolution`：**341 / 95 / 50**，当前 RabbitBin 为 **286 / 84 / 33**，冻结 MetaCAT v1.0.6 为 **350 / 89 / 42**。Marine 仍需至少净增 10 个 HQ。没有把不同配置在三套上的最大值拼成一个结果，也没有把任何实验改为生产默认。

计时主要是复用特征、marker 和前序候选的机制消融，**不是新算法的完整 BAM 起算耗时**。没有候选同时证明逐套超过 MetaCAT 和逐套总耗时 <=2 倍。尤其不能将组合器本身的 6.46 / 2.77 / 1.81 秒当作整个组合方案成本。

本轮覆盖了已提出的主要机制，不等于穷尽所有可能算法。三套结果被反复用于离线诊断并指导后续研究，因此它们是探索性 benchmark；即使某一候选越线，也需要冻结方法后的独立数据检验，不能宣称已证明泛化优势。

**协议与完整结果**

- 主指标：gold-bp completeness >90%、purity >95%，预测 bin >=200,000 bp。分母保留全部 gold contig。这不是 CheckM/CheckM2 的 SCG 估计，也不是完整 MIMAG 标准。
- 每个配置在三个数据集使用同一规则；gold 只进入外部评估和明确标记的离线诊断。拟合、运行时触发、初始化、候选筛选、阈值计算均不读取 gold。
- 当前基线冻结于 `7d67e05dc3f8a75b31b51d8204f2ea1be15651ea`，二进制 SHA-256 见 [manifest.json](manifest.json)。组装、BAM 列表和 gold 身份在外部结果目录每套的 `identity.json`。
- MetaCAT 是已有 v1.0.6 同协议结果，不是本轮重跑整条 MetaCAT 流程。历史 MetaCAT 用 128 线程，本轮 RabbitBin 主流程用 64 线程；不据此报告严格的 MetaCAT 时间加速比。
- [results.tsv](results.tsv) / [results.json](results.json)：全部 243 条结果，包括退化路线、机制耗时、RSS 和计时范围；[configurations.json](configurations.json)：配置矩阵。
- [selected_metrics.json](selected_metrics.json)：额外独立评估，包含独立 HQ genome 数、micro recall、已分箱 bp 和成员哈希。
- [verification.json](verification.json)：当前 C++ 默认路径在三个冻结 cache 上与新跑基线成员表逐字节一致；两个主要组合器从原候选表重放也逐字节一致。此前新鲜 BAM 的 fragment 导出也验证了三套默认成员不变。

**主要质量结果**

| 固定配置 / 机制 | Marine HQ | Plant HQ | Strain HQ |
|---|---:|---:|---:|
| 当前 RabbitBin 基线 | 286 | 84 | 33 |
| MetaCAT v1.0.6，已有冻结结果 | 350 | 89 | 42 |
| 严格超过 MetaCAT 的最低值 | 351 | 90 | 43 |
| `recruit_calibrated`：长度噪声 + 实测片段校准，仅招募 | 327 | 92 | 28 |
| `mixture_soft`：稀疏软责任混合 | 299 | 91 | 30 |
| `mixture_hard`：相同特征的硬归属混合 | 299 | 90 | 30 |
| `mixture_preserve`：有边界限制的重分配 | 320 | 88 | 28 |
| `merge_marker`：SCG 冲突阻止 proto-bin 合并 | 289 | 83 | 44 |
| `merge_marker_recruit`：SCG 合并 + 校准招募 | 332 | 92 | 45 |
| `recursive_repaired`：上项加局部质量反馈拆分 | 333 | 94 | 45 |
| `ensemble_multiresolution`：10 来源，marker 评分选择 | **341** | **95** | **50** |
| `ensemble_consensus`：长核心一致性、只保留完整候选 | 340 | 91 | 51 |
| `ensemble_consensus_all`：宽候选池加一致性 | 337 | 89 | 58 |
| `consensus_all_recruit`：上项核心重招募 | 322 | 93 | 59 |
| `block_gaussian`：分块收缩协方差 | 331 | 89 | 28 |
| `block_merged`：SCG 合并 + 分块协方差 | 329 | 90 | 43 |
| `recruit_student`：方差匹配的 Student-t 预测 | 325 | 90 | 26 |
| `recruit_matched_loo`：校准/预测使用相同方差估计式 | 321 | 88 | 28 |
| `short_recruit`：补充接近目标短序列长度的实测半片段 | 320 | 90 | 28 |
| `ensemble_vote_half`：匹配长核心后按来源投票重建候选 | 339 | 94 | 49 |

独立评估确认选定主要配置的 HQ bin 数等于独立 HQ genome 数，没有重复恢复同一 genome 来抬高 HQ。

**precision/recall 的实际取舍**

precision 是 bp 加权 purity；micro recall 是各输出 bin 的 dominant-genome bp 之和 / 全部 gold bp。micro recall 不惩罚同一 genome 被拆散，因此另保留 best-bin weighted recall 和 macro completeness，不将不同平均口径拼成 F1。

| 数据 | 方法 | HQ | bp precision | micro recall |
|---|---|---:|---:|---:|
| Marine | RabbitBin 基线 | 286 | .9264 | .5958 |
| Marine | MetaCAT | 350 | .9521 | .6767 |
| Marine | 多划分组合 | 341 | .9283 | .6627 |
| Marine | 核心一致性组合 | 340 | .9744 | .6234 |
| Plant | RabbitBin 基线 | 84 | .9801 | .3259 |
| Plant | MetaCAT | 89 | .9776 | .3093 |
| Plant | 多划分组合 | 95 | .9693 | .3745 |
| Plant | 核心一致性组合 | 91 | .9926 | .3294 |
| Strain | RabbitBin 基线 | 33 | .4038 | .3242 |
| Strain | MetaCAT | 42 | .5891 | .3268 |
| Strain | 多划分组合 | 50 | .7615 | .2723 |
| Strain | 核心一致性组合 | 51 | .8102 | .2515 |

多划分组合在 Strain 的 precision/HQ 提升伴随已分箱量和 recall 下降，不能描述成精度指标全面超过 MetaCAT。宽候选池加一致性可达到 Strain 58 HQ、precision .7304、micro recall .3887，但同配置的 Marine/Plant 是 337/89 HQ，仍不达标。

**LPA、MetaCAT、DecBin 对照回答了什么**

1. 单独软化传播不够。同一 RabbitBin 图、初始化和后处理，硬传播是 290/82/35，宽度 4 的软传播是 277/59/34；加长 contig 锚点后均为 288/83/33。这一有限宽度近似不是完整 MetaCAT 半监督传播。结合此前 Infomap/Leiden 结果，不能把单换聚类器视为解决方案，也不能据此证明所有 LPA 的理论上限。
2. 显式 bin 模型有价值，但当前软责任迭代不优于简单招募。单步校准招募在 Marine 净增 41 HQ；SCG 防冲突合并在 Strain 优于相近的无 marker 合并。结果支持短 contig 不确定性、跨 bin 纠错和生物学冲突证据这一方向，不支持将收益仅归因于去掉 LPA。
3. 直接调用 MetaCAT `SWDPGMM` 源码，在本轮特征、RabbitBin 核心、最多 6 次迭代下为 305/82/25；coverage 降维版 305/82/21；SCG 数估 K 后独立 KMeans 初始化为 67/9/26。这里更换了初始化/特征/迭代预算，不能当作完整 MetaCAT 复现或证明上游模型无效。Marine 完整协方差这一单项已耗时 92.73 秒。
4. 已实现 CPU 小型去噪 autoencoder 与 DEC 风格 `q²/f` 反馈，分别检查固定中心/更新中心。固定 encoder 为 303/91/30，两种 DEC 为 301/90/30，未观察到反馈收益。它不是 DecBin 的完整 VAE、数据流程或官方训练复现。论文和源码审查见[架构审查](../../docs/architecture-review-20261030.md)。
5. 候选通道也作了对照。`max-edges=400` 为 284/84/29；MetaCAT 长度感知 composition gate 为 281/81/32；与 coverage 几何融合为 286/80/33；补独立 coverage 近邻为 288/81/34。加校准招募仍未超过最佳组合。composition 模型输入是原始 canonical 4-mer 频率，不是 PMH 分数。
6. 候选更多不等于更好。无一致性约束的全机制组合退到 299/79/55；一致性恢复部分质量，仍未补上 Marine 缺口。对最佳 10 来源池的 gold-only 诊断发现 HQ genome 并集只有 350，组合输出 341。并集既不是合法的不重叠分箱，也不是可实现收益；只改该池的选择器、只选完整原候选，不足以严格超过 350。

**时间和内存边界**

| 阶段 | Marine 秒 | Plant 秒 | Strain 秒 | 范围 |
|---|---:|---:|---:|---|
| 新跑原版基线 | 22.98 | 40.51 | 79.80 | BAM → members，64 线程 |
| 同次扫描额外导出半片段深度 | 22.65 | 30.12 | 79.18 | 原流程 + 深度侧输出；不含片段 composition |
| 整条 contig 4-mer 导出 | 4.59 | 4.31 | 2.45 | 额外阶段 |
| 半片段 4-mer 导出 | 3.35 | 3.20 | 1.52 | 额外阶段 |
| 校准招募 | 6.94 | 6.20 | 2.84 | 复用输入，不含提取/准备 |
| SCG 合并 + 校准招募 | 7.73 | 7.00 | 3.44 | 复用输入，不含 marker |
| 多划分组合器 | 6.46 | 2.77 | 1.81 | 不含全部 10 个候选来源 |
| SWDPGMM，6 次迭代 | 92.73 | 30.96 | 74.75 | 复用输入，不含提取/准备 |

单次基线峰值 RSS 约 1513 / 2683 / 592 MiB；半片段导出流程约 1626 / 2792 / 490 MiB。缓存、系统负载和阶段并发未完全对齐，Plant 的 40.51 与 30.12 秒不能解释成打开新功能反而加速。完整表保留每项 RSS；这是 `/usr/bin/time` 的进程/子进程最大 RSS，**不是并行进程树 RSS 之和**，不能替代完整组合方案的峰值内存测量。

原 marker 生成历史单项成本为 193.41 / 276.83 / 85.98 秒。另实跑 Prodigal 2.6.3 + 同一 120-profile HMM 的 Marine 对照：分片 11.85 秒、基因预测 347.80 秒、搜索 49.14 秒，总计 409.06 秒（外层 wall 409.39 秒）。该路线不适合当前 Marine 预算；其 marker 集不同于 FragGeneScan，未把替换后的质量当成已验证。最初一次在 HMM 可执行权限处失败，复制到本实验 `bin/` 后完整重跑，成功数据不复用失败运行的计时。

无 marker 的轻量模型有速度探索价值但质量不达标；有 marker 的 HQ 收益不能省略预计算成本后宣称 <=2 倍。当前没有完成达标新方案的最终端到端速度验收。

**代码与验证**

生产源码增加显式开启的研究接口，默认分箱路径仍保持原行为：

- `--research-graph PREFIX` 导出 scored graph 和节点身份；`--research-graph-input PREFIX` 验证节点名/长度、边界、排序、唯一性、有限权重和完整文件尺寸后导入。
- `--research-labels TSV` 在 LPA 位置导入 `index, contig_name, cluster_id`（无标题，tab 分隔）。负值表示初始未分箱；singleton rescue、拆分和招募仍按其他参数执行。隔离初始归属需显式加 `--no-singleton-rescue --no-split --no-recruit`。
- `--export-fragment-depth PREFIX --fragment-min-length 1000` 在同次 BAM 扫描按真实 CIGAR 统计左右不重叠半片段，分别处理 edge trim、M/=/X、MAPQ 与 B2 回退；不复制父深度。当前只支持 fresh BAM、dual-depth、means-only 路径。

新模型在本目录 Python 中，尚未接入生产默认尾部：`models.py` 是稀疏预测/混合/合并；`block_model.py` 是协方差对照；`propagation.py` / `soft_propagation.cpp` 是同图传播；`advanced.py` 是上游调用及小 encoder；`recursive.py` / `ensemble.py` 是反馈与组合；`edge_models.py` / `wide.py` 是图对照。

验证包含 15 个 CTest 和 11 个 Python 数学/接口测试：真实 CIGAR 计数的独立 synthetic oracle、长度边界、1/4 线程、不同 shard 数、强制回退；图往返和坏输入拒绝；隔离节点/负标签；独立 evaluator 读写；稀疏传播截断后不虚增置信度及锚点固定；长度不确定性；marker 不与自身冲突；Student-t / 多元密度与 SciPy 对照；parent leave-out 与逐项重拟合一致；encoder / DEC 有限差分梯度。

校准仍有限制：父 contig 从 bin 拟合中剔除，但全局噪声/PCA 通常使用全部真实半片段，整个流程并非严格 cross-fit；正类来自伪核心，不能把分数或 FPR 当作生物学错误概率。默认 `recruit_calibrated` 的 leave-out 方差是保守代理，与预测的内在方差估计式不同；新增 `*_matched_loo` 对照未得到更好 HQ。HGB 同样使用伪正负类，没有生物学错误率保证。

**本机复现**

大文件、成员表、日志和逐项元数据在 `/home/bigssd/zt/runs/rabbitbin_architecture_20261030/{marine,plant_associated,strain_madness}/`。本目录保存源码、配置和小汇总；`bin/` 与 `__pycache__/` 不纳入版本控制。冻结二进制仍保留于 `bin/rabbitbin-baseline`。

从 RabbitBin 根目录执行：

```bash
bash experiments/architecture_search_20261030/build_helpers.sh
cmake --build build -j 8
ctest --test-dir build --output-on-failure
```

本轮复用 `../RabbitBin_stage_audit/experiments/candidate_stage/venv/bin/python`，未修改其依赖。新环境版本见 [requirements.txt](requirements.txt)。以下 `python` 表示已激活这些依赖的解释器：

```bash
python -m unittest discover -s experiments/architecture_search_20261030 -p test_models.py
python experiments/architecture_search_20261030/run.py --threads 4
python experiments/architecture_search_20261030/summarize.py
python experiments/architecture_search_20261030/evaluate_selected.py
python experiments/architecture_search_20261030/verify_selected.py
```

`run.py` 按依赖可用的顺序遍历三套；已有 `.json` 会跳过拟合但重新评估成员表。它不是完整计时命令。单独执行组合方法前需生成 `pool`；递归/核心重招募也依赖 `source/initial_source`。强制重跑时用独立备份目录保存旧输出，勿静默覆盖后混报旧计时。

首次重建需先在 `bin/rabbitbin-baseline` 放入冻结提交二进制，再执行 `baseline.py`。普通 `model_inputs.npz` 使用此前 `RabbitBin_stage_audit/experiments/self_joint/results/{dataset}/halves` 的真实半片段；这项外部依赖明确保留。新短片段对照由 `short_fragments.py` 从 BAM 生成。完整迁移需要这些输入和 marker 图谱，或按同源码重提取并校验身份。上游 SWDPGMM、composition 模型、marker 数据来自同级 `MetaCAT/MetaCAT`，版本见[源码身份清单](../../docs/architecture-review-20261030/sources.json)。早期运行未逐项记录完整源码哈希，后期 `.json` 已增加；不能把最终代码快照冒充每个历史运行的精确源码快照。

当前更有证据的方向是：保留快速图作为候选/初始化，围绕稳定核心做长度条件化招募、允许重新打开已有 bin 的纠错，并寻找便宜可靠的污染证据。现有实现仍不足以满足 Marine HQ 和完整性能预算，不能宣称已经优于 MetaCAT。
