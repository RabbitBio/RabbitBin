**2026-11-03 marker 数据结构优化更新：** 精确种子索引从 14.56 MB 压到 2.08 MB，HMM 省去未使用的比对展示，并对已完成 null2 的 domain 使用滚动状态。三套各两次完整冷读为 Marine **26.014 / 26.001 秒**、Plant **42.562 / 42.174 秒**、Strain **82.112 / 81.454 秒**；marker、最终成员表及已检查特征/候选均与上轮最终版本逐字节一致，HQ 仍为 **341/96/50**。Marine marker 累计 CPU 降低约 14.9%，但总时间仍约 26.01 秒，未追平原版，峰值内存未明显下降，Marine HQ 仍低于 MetaCAT 350。全部样本计算和种子/索引生成包含在计时内。详见[性能报告](../experiments/performance_20261031/README.md)。

**2026-10-31 通用性能优化更新：** 固定版本每套冷读两次，Marine **25.94–26.08 秒**、Plant **42.56–42.69 秒**、Strain **81.37–81.45 秒**，HQ 保持 **341/96/50**。采用通用源码优化及 GCC 14.2.1，未按数据集或 CPU 型号分支。Marine 比前轮缩短约 5.8%，仍比本轮原版约 **22.34 秒**慢 **16.4%**；内存峰值没有下降，计算成本未大幅降低。三套输入派生特征及 marker 一致；Plant 的 native_power2 候选和最终 2 条 contig 发生变化，HQ 不变，precision/recall 有微小下降。Marine HQ 仍低于 MetaCAT 350。完整样本计算包含在计时内。详见[性能报告](../experiments/performance_20261031/README.md)。

**2026-10-31 架构实验更新：** 此前已实现并完成 80 个改动配置在三套 CAMI2 的实测。当时最好的统一配置为 341/95/50 HQ，Marine 仍低于 MetaCAT 350；当时尚未通过完整 <=2 倍耗时验收。单独软化 LPA、增加混合模型迭代或加入 DEC 反馈均未带来通用收益。实验代码、全部失败/成功结果、precision/recall 取舍和验证入口见[架构实验报告](../experiments/architecture_search_20261030/README.md)。下文保留最初源码审查时的判断与待验证假设，不能把其提案当作后续已经证实的结论。

本次审查的建议是：**保留 RabbitBin 的快速 PMH 图，把 Fisher-LPA 降为初始化；最终归属交给长度及噪声感知的稀疏混合模型，并允许 bin 级再分配、合并和拆分。** 用户怀疑 LPA 限制上限是合理的研究方向，但现有证据更指向“硬标签局部更新 + 初始分箱缺少纠错”，尚不能归因于 LPA 这一类算法本身。MetaCAT 自己也使用标签传播，关键差别在于种子约束、软归属、混合模型及递归质量反馈。

这是依据源码和已有结果作出的研究优先级判断，尚不是已验证的新算法。此次完成了参考源码审读、历史结果核对和三套数据的额外离线诊断；没有训练新模型、运行新的分箱实验或修改生产算法。

用户已明确主指标为 HQ bin 数（完整度 >90%、污染 <5%），兼顾 precision/recall，精度优先，接受从已有 BAM 起算的总耗时约为当前路线的 **1.5–2 倍**。这里继续使用本项目的 CAMI gold-bp 评估，即 purity >95%、completeness >90%，预测 bin >=200 kb；它不是 CheckM/CheckM2 的 SCG 污染估计，也不包含完整 MIMAG 的 rRNA/tRNA 条件。后续把逐套 <=2 倍总耗时作为验收上限、1.5 倍作为优化目标，峰值 RSS 逐套报告；用户尚未指定内存倍率，不另设已获同意的内存上限。这些是预算，不是已达到的结果。

“高精度非 AI 方法”的比较对象按用户补充聚焦于 **MetaCAT**，并以同作者前作 **MetaDecoder** 解释相关机制，不展开传统 binner 名单。这里的“非 AI”按不使用深度神经网络理解；GMM、SVM、半监督传播仍属于统计学习/机器学习方法。没有依据宣称 MetaDecoder 在本地三套数据上超过 MetaCAT。

**审查范围与基线**

| 对象 | 本次实际核对版本 | 作用 |
|---|---|---|
| RabbitBin 当前工作树 | `7d67e05` | 架构和修改落点 |
| RabbitBin 历史实验 | `bf9e101` 基础上带审计/图导出补丁；冻结在 `paper_main_286_84_33` | HQ 差距与机制诊断 |
| MetaCAT 本地评测 | v1.0.6，`548213c` | 已有 350/89/42 HQ 的直接比较对象 |
| MetaCAT 当前上游 | v1.0.7，`5de573fbce0a6549010b07002e278620a7da22b9` | 核对最新公开实现；核心 affinity、coverage、k-mer、seed score、传播和混合模型文件与本地一致，`cluster.py` 的差别是空 seed 时的退出处理 |
| DecBin 当前上游 | `1b17670a7752c4415240801541de81e7cb567148` | 阅读源文件，并核对 README 安装的 wheel 中四个关键训练文件与仓库源码一致 |
| DecBin 论文 | DOI `10.1093/bib/bbag571`，PMC13662220 | 方法、数据范围及论文/代码差异 |
| MetaDecoder 公开源码 | `f0b4d33c6fcb92b2b5c3861795837319c7003302` | 作为 MetaCAT 的方法沿革对照：加权 DPGMM、种子选择、composition 概率与 coverage GMM |

当前 RabbitBin 与历史基线不能视为完全相同：例如当前 `rb_split.cpp` 对少于 6 条 contig 的 bin 跳过拆分，历史基线对应位置没有这一判断。后续实验需要重新冻结当前源码、二进制和输出。源版本、文件 SHA-256 与获取地址见 [sources.json](architecture-review-20261030/sources.json)。

| CAMI2 数据 | 冻结 RabbitBin HQ | MetaCAT v1.0.6 HQ | 严格超过此比较对象的最低 HQ | 相对冻结 RabbitBin 所需净增 |
|---|---:|---:|---:|---:|
| Marine | 286 | 350 | 351 | +65 |
| Plant-associated | 84 | 89 | 90 | +6 |
| Strain-madness | 33 | 42 | 43 | +10 |

上表的 HQ 已用原成员表和哈希一致的 gold 重新计算，三套均与历史结果一致，HQ bin 数与独立 HQ genome 数也一致。完整度分母保留全部 gold contig，没有把低于输入长度阈值的序列从分母删去。它不代表当前 HEAD 的一次新 benchmark。历史质量出处为 [RabbitBin 同次运行归档](../../paper_main_286_84_33/README.md)和 [MetaCAT 比较表](../../MetaCAT/benchmark_cami2/comparison.tsv)。

历史 MetaCAT provenance 为 128 线程，RabbitBin 阶段实验常用 64 线程；缓存冷热也不匹配。历史耗时可用于判断数量级，不能直接作严格加速比或本次性能验收。

**真正需要补的 HQ，主要卡在哪里**

本次新增诊断对每个“MetaCAT 有 HQ、RabbitBin 没有 HQ”的 genome，找到 RabbitBin 中包含该 genome 正确 bp 最多的 >=200 kb bin，再按该 genome 的纯度和完整度分类。这里描述当前缺口，不把类别数量当成某项改造必然带来的 HQ 增量。

| MetaCAT 独有 HQ 的 genome | Marine | Plant-associated | Strain-madness |
|---|---:|---:|---:|
| 总数 | 68 | 10 | 16 |
| RabbitBin 主要 bin 纯度 >95%，但完整度 <=90% | **53** | **5** | **15** |
| 完整度 >90%，但纯度 <=95% | 13 | 5 | 0 |
| 两项都不满足 | 2 | 0 | 1 |
| 上述纯净但不完整者中，完整度在 80–90% | 31 | 1 | 1 |
| 上述纯净但不完整者中，完整度 <70% | 8 | 2 | **13** |

Marine 的补齐空间很明确，但仅推动“接近 90%”的 bin 还不够：全部 RabbitBin 输出中，纯度 >95% 且完整度在 80–90% 的 bin 只有 38 个；假设只让这些 bin 过线且其余输出不变，也只有 286+38=324 个 HQ，仍不到 351。Strain 的主要缺口则是较深的 fragmentation，不能只做临界阈值微调。Plant 的差距一半涉及纯度，不能只加招募。

这与已有阶段审计相互补充：在 MetaCAT 独有 HQ 的正确 bp 中，Marine 缺失片段的 55.5% 长度为 1000–2499 bp；Plant/Strain 分别有 72.4%/44.0% 属于“已有同-genome 路径连到主要 bin，但最终在其他位置”的片段；Strain 另有 31.3% 在 PMH 自身/互惠 top-200 阶段丢失。**这些百分比的分母是缺失的正确 bp，不是 HQ genome 数。** 来源：[candidate-stage 审计](../../RabbitBin_stage_audit/experiments/candidate_stage/README.md)。

新增诊断原始结果、输入 SHA-256 见 [hq_gap_audit.json](architecture-review-20261030/hq_gap_audit.json)，可用 [audit_hq_gap.py](architecture-review-20261030/audit_hq_gap.py)复算。该脚本只读取既有成员和 gold，不调用 binner，不训练模型。

**当前实现中，最有价值的四处改进空间**

1. **建图与招募使用的证据不一致。** 多样本建图最终使用 `min(max(Spearman,0), Jcov)`，composition 仅负责候选；最终招募只保留 rank-cosine。与某个核心覆盖度成固定倍数的 contig 可以有相同的秩向量，招募因而失去对丰度幅度差异的辨别。单纯把原始 Jaccard 硬阈值搬过来也有风险：短 contig 的估计噪声更大，可能损失需要的完整度。应检验长度/噪声校准后的幅度证据。代码：[最终边权](../src/rabbitbin.cpp:946)、[composition 在有 coverage 时不进入最终权重](../src/rabbitbin.cpp:991)、[招募评分](../src/impl/rb_split.cpp:629)。
2. **招募的校准目标不是生物学错误率。** 当前把已有核心成员返回原 bin 视为正类，转到其他核心视为负类，并在长 contig 上选择一个全局阈值，供长短 contig 共用。同一 genome 被分成两个 bin 时，“返回另一个 bin”不一定是生物学错误；已有核心污染也可能被当成正确标签。`FPR <=0.05` 因而不能解读成输出 contamination <5%，也没有自动控制 bp 加权污染。代码：[长 contig 留一校准](../src/impl/rb_split.cpp:638)、[ROC 阈值选择](../src/impl/rb_recruit.h:40)、[相同阈值用于所有候选](../src/impl/rb_split.cpp:713)。这是机制风险，尚未量化其对各套 HQ 的独立贡献。
3. **默认尾部只拆分和吸收未分箱 contig，不能修复已有碎片划分。** 已分箱 contig 被 `binned[c]` 跳过，已有 bin 之间没有默认的再分配/合并步骤。Plant/Strain 的“分到其他 bin”无法靠增加招募解决。已有可选 multilevel 聚合不能等同于一个经过校准的 bin 分布模型；此前简单合并也没有稳定收益。代码：[招募跳过已分箱项](../src/impl/rb_split.cpp:728)、[默认 refine 顺序](../src/rabbitbin.cpp:5752)。
4. **小 bin 在联合判断之前被解散。** abundance split 不保留不足 200 kb 的父 bin，拆分后的不足 200 kb 子 bin 也从 bin 集合中移除；这些 contig 后续可以作为未分箱候选被招募，但组级结构已经丢失。可以把它们保留为内部 proto-bin，到最后仍执行相同的 200 kb 输出门槛，检验组级证据是否能帮助补齐。它可能同时保留污染片段，所以必须和可信度模型一起评估。代码：[父/子 bin 的早期尺寸处理](../src/impl/rb_split.cpp:256)。

另一个容易混淆的实现细节：当前候选前移的是 Spearman 的安全预筛，完整 Jcov 检查仍在 mutual top-N 之后。不能把它写成“候选占位前已经通过全部 coverage 条件”。见 [abundance-first 条件](../src/impl/rb_graph.cpp:632)和 [post-top-N 评分](../src/rabbitbin.cpp:1000)。此前将完整 coverage 条件前移的实验已经改变过图，并未获得三套通用收益。

**MetaCAT 值得借鉴的是如何表达可靠性和引入质量反馈**

MetaCAT 的 coverage affinity 使用均值与方差，计算各样本正态分布的 Bhattacharyya 系数的平均对数；composition affinity 则把 136 维 canonical 4-mer 的距离，通过依赖双方长度的模型转成 log score。候选排序用两项 log score 的加权和。它不是只把两个原始特征块等权拼接。[coverage 模型](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/coverage_model.py#L4)、[长度感知 composition 模型](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/kmer_frequency_model.py#L22)、[affinity 融合](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/affinity_model.py#L55)。

其 marker 参与 seed 划分、模型权重选择和递归质量判断；随后根据条件使用半监督传播或带长度权重的稀疏混合模型。RabbitBin 现有的晚期 marker split 并没有复现这套反馈机制。[seed 模型选择](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/semi_supervised_model.py#L10)、[marker score](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/score_model.py#L12)、[递归分箱及 SWDPGMM 分支](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/cluster.py#L252)。

适合转移的原则是“相同观测差异在不同长度/噪声条件下，可信度不同”，以及“用 bin 层面的证据检查局部划分”。不应直接照搬它的长度模型常数或把 affinity 当作已校准的同-genome 后验。RabbitBin 当前 BAM 快路径只保留均值和 MAPQ 辅助通道，特意不分配方差矩阵；打开一个参数不能免费得到 MetaCAT 的方差模型。已有路径中部分 variance 字段甚至只是兼容输出的零值。见 [BAM 均值快路径](../src/rabbitbin.cpp:3842)及 [depth 方差说明](../src/rabbit_depth.cpp:454)。

在速度预算下，优先用同一次 BAM 扫描中少量真实片段的覆盖度差异估计噪声，不必立即恢复全 contig、全碱基的方差计算。这种片段噪声与 MetaCAT 的逐位置 coverage 方差含义不同，必须作为新近似验证。已有 `self_joint` 实验具有真实 CIGAR 分段计数，可复用提取接口；其原来的全局线性度量没有通用收益。

完整 marker 生成也不能默认算作免费：历史三套 seed 阶段为约 193/277/86 秒，晚期 marker split 的 HQ 是 243/78/33。若已有 marker，可用作独立的局部冲突证据；若需要新生成，应单列高精度配置并将生成成本计入端到端时间。[已有 MetaCAT 借鉴实验](../../RabbitBin_metacat_experiment/experiments/metacat_borrow/README.md)。

**LPA 到底是不是上限：需要区分三种不同的归属机制**

| 机制 | 归属如何决定 | 什么能纠正初始错误 | 主要代价/局限 |
|---|---|---|---|
| RabbitBin 默认 Fisher-LPA | 每条 contig 只比较邻居当前硬标签，聚合边支持后选一个标签 | 邻居换标签可触发重算；后续 abundance split 可拆分，但默认 recruit 不移动已分箱成员 | 没有显式 bin 特征分布或 marker 冲突；局部稳定不等于完整 genome |
| MetaCAT 半监督传播 | 维护 contig 对多个 seed 类别的软归属，归一化传播后固定已有标签；置信度不足可拒绝 | marker 种子参与初始化与权重选择，分阶段放宽边/归属阈值，外层递归评估 | 依赖种子与 affinity 质量；软分数本身不保证是生物学正确概率 |
| MetaCAT SWDPGMM 分支 | 用联合特征、长度权重、各成分均值和完整协方差交替更新软归属与分布参数 | 初始种子在此分支用于初始化，随后可重新归属；无支持成分可移除；外层再判断是否需要重分 | 是否启用取决于规模、种子和 N50；单次调用没有任意新增成分的机制 |
| MetaDecoder 两层模型 | 初始加权 DPGMM；局部 marker 种子产生 composition 概率，作为 coverage GMM 的先验参与迭代 | 软归属与参数交替更新、收缩低权重成分、局部再聚类 | 全量 dense 责任矩阵、完整协方差和种子计算都不能直接视为低成本 |

RabbitBin 的 [Fisher 聚合注释](../src/impl/rb_cluster.cpp:24)已经明确：`1-w` 并非独立且校准过的 p-value。大量相关邻居的重复支持，不能解释成相同数量的独立生物学证据。[硬标签更新](../src/impl/rb_cluster.cpp:642)只考虑邻居标签，平分时保留原标签；[循环冻结](../src/impl/rb_cluster.cpp:711)保证停止，并不证明达到某个 genome 质量目标。当前实现也没有给出一个每步单调改善的、经过校准的全局分箱目标。这里不是说所有 LPA 都没有优化解释。

这类局部更新存在两种值得检验的风险：一个 genome 被切成数个内部支持强的子团，每条 contig 单独搬走都不合算；一个错误吸收已经得到大量局部邻居支持，没有跨 bin 分布或负证据使它退出。后续只对未分箱 contig 招募，会继续保留这些初始选择。已有审计中，那些“正确路径连通但在其他 bin”的 bp，约 93%/92%/85% 在当前 bin 的直接边权总和不小于目标 bin；这支持“仅改成邻边求和未必解决”的判断，但边权和并非 Fisher 分数，不能拿它当作 Fisher 局部最优的严格证明。[审计来源](../../RabbitBin_stage_audit/experiments/candidate_stage/README.md)。

MetaCAT 的 [labelPropagation](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/label_propagation.py#L37)则显式计算 `Z <- normalize(A @ Z)`，把已标记行恢复为锚点，在迭代结束后取最大归属，并以 `minP` 拒绝低置信度项。[分阶段传播](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/semi_supervised_model.py#L44)与 marker 质量选择共同作用。因此“MetaCAT 也叫 LPA”不能证明 RabbitBin 当前聚类器没有问题；“RabbitBin 用 LPA”同样不能证明换一个社区发现器就能解决。

已有同图替换结果也限定了结论：Infomap 为 **292/78/36 HQ**，Leiden 为 **271/73/37**，都没有三套共同提升；Infomap 在 Marine 的额外聚类时间约 46.94 秒。稳定 log-tail 后仍是 286/84/33，说明先前检查到的数值饱和并未解释 HQ 差距。这些结果排除了几种简单替换的充分性，**没有排除带分布模型、锚点和跨 bin 纠错的聚类方法**。

SWDPGMM 更接近本轮值得试的变化：各 contig 的归属可随 bin 模型更新，不仅取决于固定图上的相邻标签。但它不是每个子问题必走的流程，历史日志未在本次核对中给出三套各分支的调用量，不能把 MetaCAT 的全部优势归因于混合模型。后续应记录各分支处理的 contig/bp、时间及输出 HQ 来源。[条件与递归调用](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/cluster.py#L252)。

还需避免一个性能误读：MetaCAT 默认只保存每条 contig 最高的 5 个责任值，**但先对全部 K 个成分评分，再取 top-5**，且评分使用完整协方差。稀疏存储不等于只计算 5 个候选。RabbitBin 若要控制在 1.5–2 倍，应让候选 bin 的生成和打分都稀疏，而不是直接移植此循环。[全成分评分与稀疏化](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/swdpgmm_cpu.py#L152)、[参数与归属交替更新](https://github.com/liu-congcong/MetaCAT/blob/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT/swdpgmm_cpu.py#L255)。

**MetaDecoder 提供的对照：composition 要继续参与最终归属**

MetaDecoder 的初始加权 DPGMM 按长度参与成分权重、均值与协方差估计，低权重成分可被收缩，然后重新归一化归属。局部阶段用 marker 种子抽样片段训练 composition SVM，将其 log 概率交给 coverage GMM；coverage GMM 的迭代持续受这一先验约束。与 RabbitBin 当前“composition 选候选、有 coverage 时最终边权不再使用 composition”的机制相比，这是明确不同的信息流。[加权 DPGMM 与收缩](https://github.com/liu-congcong/MetaDecoder/blob/f0b4d33c6fcb92b2b5c3861795837319c7003302/metadecoder/dirichlet_process_gaussian_mixture.py#L106)、[composition 到 coverage 的调用链](https://github.com/liu-congcong/MetaDecoder/blob/f0b4d33c6fcb92b2b5c3861795837319c7003302/metadecoder/metadecoder_cluster.py#L283)、[coverage 先验及软归属更新](https://github.com/liu-congcong/MetaDecoder/blob/f0b4d33c6fcb92b2b5c3861795837319c7003302/metadecoder/coverage_model.py#L55)。

可转移的是“composition 与 coverage 共同判断归属，且允许模型和归属交替纠错”，不一定是 RBF-SVM 本身。需要保留长度和测量噪声差异，避免再次退回已经失败的全局拼接/白化距离。MetaDecoder 的全量 dense 模型和 marker 流程不是本次直接替换建议，其代码也不能证明用户的 CAMI2 三套 HQ 会提高。

**DecBin 的启发与转移边界**

DecBin 面向原始长 reads，使用 4-mer composition 和全 reads 数据中的 15-mer 计数直方图，经过 VAE 后用 DBI 指导的搜索选择 K，再用聚类目标调整表示。论文主要模拟数据是 sim10/sim30/sim70；其结果不能直接证明 CAMI2 三套 contig+BAM 任务会获益。可借鉴的是“聚类归属反过来影响表示/模型”，不是原样替换输入、全局 K 和训练流程。[论文全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13662220/)、[特征入口](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/pipelines.py#L20)。

源码需要特别注意以下差异：

| 项目 | 论文/方法描述 | 核对到的公开训练入口 |
|---|---|---|
| 聚类中心 | 与 encoder 联合优化 | KMeans 初始化后，`requires_grad=False`；encoder 仍从 KL 聚类损失获得梯度 |
| K 的范围 | 基于近似物种数；模拟实验用预定义物种数初始化范围 | 无 `--nsp` 时为 2–100；传入时为 0.5–1.5 倍 `nsp` |
| 4-mer 重构权重 | composition 为 1 | `hyper_params.json` 中 136 维配置为 10 |
| coverage 直方图宽度 | 10 | 预训练 CLI 默认 `bin-size=12` |
| 批大小 | 方法设置为 1024 | VAE loader 默认 1024，DEC CLI 默认 30000 |

依据：[DEC 训练及 K 搜索](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/vae_dec/dec_utils.py#L60)、[聚类核与目标分布](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/vae_dec/DEC.py#L26)、[loss 权重](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/vae_dec/hyper_params.json)、[预训练参数](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/vae_pretrain.py#L10)、[DEC CLI](https://github.com/LorMeBioAI/DecBin/blob/1b17670a7752c4415240801541de81e7cb567148/decbin/dec_train.py#L6)。这些差异限制的是“直接复现”的解释，不据此推断论文结果无效。

因此，RabbitBin 第一轮应借用局部归属与模型交替更新的思想，检验它是否值得付出额外计算；这不等同于复现深度 DEC。DBI 可作辅助诊断，不应直接变成 HQ 优化目标。也不能用 CAMI gold 的物种数给 K 范围，再把结果称为无监督性能。若后续引入 encoder，应把“固定表示”与“聚类反馈更新表示”分开消融，确认收益确实来自反馈。

**建议的改造顺序和代码落点**

建议的整体数据流如下。图中的新模块都是待验证设计，当前未实现。

```mermaid
flowchart LR
    A[现有 FASTA / BAM 快路径] --> B[PMH 候选图与 Fisher-LPA]
    B --> C[现有拆分生成初始 bin / proto-bin]
    A --> D[抽样片段噪声与长度校准]
    C --> E[稀疏混合模型：软归属与 bin 参数交替更新]
    D --> E
    E --> H[bin 质量检查与局部合并 / 拆分]
    H --> E
    E --> F[长度感知的短 contig 招募与拒绝]
    D --> F
    F --> G[相同的 200 kb 输出过滤]
```

**第一步：改进归属评分和短 contig 校准。** 保持初始图及已有核心不动，先孤立验证新的 contig-to-bin 证据。保留覆盖轨迹，同时使用绝对丰度差异、canonical 4-mer、contig 长度，以及现有 MAPQ>=5/全部 reads 的比例作为可靠性信息。两个覆盖通道不是独立重复观测，不能因多了一个通道就机械地加倍置信度。

可先尝试收缩的对角 Student-t/Gaussian 覆盖度预测模型，加长度条件化的 composition 残差模型。重点是估计各维测量不确定性与 bin 内变异，避免手工给三个数据集不同权重。模型给出的是待校准的匹配分数；除非验证了分布假设和校准效果，不应称作真实污染概率。

校准应使用与目标短 contig 长度/深度分布匹配的片段，coverage 必须从真实分段 reads 计数获得；不能复制父 contig 的 coverage。按父 contig 隔离拟合与验证，并在核心统计里排除父 contig。已有其他 bin 不能一律作为可靠负类，尤其是碎片 bin；应比较多个相容核心与显式拒绝选项。验收同时观察 contig 数和 bp 加权误分，不能只看旧 ROC 数字。

这一步与已经试过的 `--seq-recruit-agree` 不同：后者只是原始 4-mer 与旧 coverage 的最优 bin 一致时再招募；它没有为新评分建立真实短片段 coverage 的条件噪声模型。但此前只得到 Marine +3 HQ，提醒我们不要预估这一步就能补足 +65。

落点是 `rb_split.cpp::recruit_unbinned_to_cores` 和 `rb_recruit.h`；可复用 `self_joint` 的片段提取设施。特征保存必须单独预算，避免重新保留全量 FASTA 和多份 float32 特征矩阵。先用固定计算预算的校准样本，流式或紧凑保存必要的 composition 摘要；压缩带来的数值变化也要验证。

**第二步：用稀疏混合模型纠正初始划分。** 这是对 Plant/Strain HQ 缺口更关键的结构变化，也是直接检验“LPA 限制上限”的主实验。LPA 只负责提供初始归属。保存不足 200 kb 的内部 proto-bin，建立稀疏 bin 邻域；邻域既可来自原图的跨 bin 支持，也应包含独立的 bin coverage/profile 近邻，否则修复不了完全断开的碎片。

每条 contig 的候选集合始终包含当前 bin，再加有限数量的图支持/特征近邻 bin 和一个未分箱选项。对这些候选计算第一步的长度/噪声感知匹配分数，归一化成软责任值，交替更新 bin 的 coverage、composition 分布与归属。先比较收缩的对角与分块协方差；不直接采用全维完整协方差，也不把这个近似模型称作已经复现 SWDPGMM。长度可以影响测量精度和统计权重，但需检查低丰度/小 genome 是否被大 bin 的先验质量压制。仅有“混合模型”这个名称并不能自动避免吞并或过拆。

在这个小邻域中比较“维持原划分、合并相容片段、拆开冲突组、重新归属边界 contig”，使用第一步的同类证据，加入留出片段预测质量与模型复杂度约束。内部更新采用同步批次，先对高歧义区域分配额外迭代预算，设统一的最大迭代数和收敛准则，不开展按 gold 选轮数或全局 K 的搜索。稳定核心的判定应有多视图一致性证据，不能只把 >=200 kb 等同于可靠；一旦出现内部冲突，也必须能重新打开核心，而非永久冻结所有初始 bin。

Marker 的角色应是种子/冲突证据和质量反馈，而非仅在末端切一刀。可先用已有 marker 做机制消融，同时单列生成成本；若只有加入 marker 才提升，就不能把收益归给更换优化器。生产方案要么证明全量 marker 成本仍在逐套预算内，要么另外验证只扫描歧义区域的方案，不能默认为免费缓存。相同 SCG 的多拷贝也可能来自真实重复或识别误差，冲突证据不应未经验证就成为所有情况下的硬规则。

这里需要检验的是**有噪声模型和留出检验的局部联合拟合**，不是简单把均值相似的 bin 合起来；后者已有失败记录。仅靠更高的局部 likelihood、silhouette 或 DBI 也不能保证 HQ 增加，必须经过三个数据集的外部评估。

代码上应在 [图销毁之前](../src/rabbitbin.cpp:5714)汇总稀疏跨 bin 支持，避免为尾部保留整张大图；在 [拆分阶段](../src/impl/rb_split.cpp:239)保存 proto-bin；在现有 split 与最终 recruit 之间放入局部优化。改变输出大小门槛不是此方案的一部分。

**第三步：仅在前两步证明了判别收益后，补第二条候选通道。** 对低支持、孤立或高歧义区域，用 coverage/可靠性模型给出少量额外候选，再经过统一的匹配证据检查。Strain 的候选 crowding 有直接证据，但扩大 N 或 PMH×coverage 排序均引入过很多错边。新候选的价值必须由“新增真/假边、最终 HQ、纯度和成本”共同判断，不能只看正确邻居覆盖率。

这一步不必再做全 contig 的 dense exact kNN：先用 bin-level 索引与有限局部候选，记录索引和筛选的漏检率。候选预算是全数据统一的计算约束，不按 Marine/Plant/Strain 名称切换规则。只有这类局部方案不足、且计算预算允许时，才值得加入小 encoder 的非线性表示与 DEC 风格反馈；完整 VAE+多次 K 搜索不作为第一轮默认替换。

**已有反证应直接约束下一轮设计**

| 已做路线 | 三套结果或限制 | 对本轮的约束 |
|---|---|---|
| PMH×coverage 联合邻居排序 | HQ 273/84/34，Marine 纯度降至 .8870 | 不重新包装为新的主方案 |
| 原图改 Infomap / Leiden | HQ 分别为 292/78/36、271/73/37；Infomap Marine 聚类本身约 47 秒 | 不优先只换社区发现器；不据此排除有分布模型的再聚类 |
| 原始 4-mer 招募 / agreement | sequence-only 271/77/33；agreement 289/84/33，内存增大 | 需要新的不确定性和目标长度校准 |
| 全局 concat / whiten / CCA | Marine/Plant 明显退化 | “统一表示”本身不是充分条件 |
| 同 contig 两半的全局 OAS Mahalanobis | joint 160/74/67，block 159/74/66，coverage-only 157/67/75 | 不能把 Strain 收益归因为跨模态耦合；下一步要检验异方差、局部反馈或独立判别信息 |
| Fisher 稳定 log-tail | HQ 仍为 286/84/33 | 数值饱和不是已经证实的主要瓶颈 |

来源分别为 [MetaCAT 借鉴实验](../../RabbitBin_metacat_experiment/experiments/metacat_borrow/README.md)、[候选与聚类审计](../../RabbitBin_stage_audit/experiments/candidate_stage/README.md)、[线性表示实验](../../RabbitBin_stage_audit/experiments/joint_representation/README.md)、[两半自监督实验](../../RabbitBin_stage_audit/experiments/self_joint/README.md)、[局部架构实验](../../RabbitBin_stage_audit/experiments/architecture_local/README.md)。已写但未运行 CAMI 的 `signal_joint/block/coverage` 仍是候选假说，不能当成有效改进引用。

**可执行的实验判定顺序**

| 实验 | 保持什么 | 隔离验证什么 |
|---|---|---|
| R0 | 当前 HEAD、固定输入与配置 | 重建三个当前基线；保存源码、二进制、输入、成员表哈希 |
| R1 | R0 的初始图和已有分箱核心 | 新的长度/噪声感知招募是否提升 HQ，且控制错误 bp |
| R2 | 与 R1 相同的特征和评分 | proto-bin + 稀疏混合模型是否改善 fragmentation，允许重分已有成员 |
| R3 | 与 R2 相同的评分及尾部 | 额外候选能否提供净收益，而非仅使图更密 |
| 可选后续 | 固定同一局部候选与初始划分 | 小 encoder 的聚类反馈是否超过固定表示；独立报告训练成本 |

R2 内优先执行下列成对消融，而非同时更换特征、种子和聚类器后统称“去掉 LPA 有效”：

| 对照 | 必须固定的条件 | 能回答的问题 |
|---|---|---|
| 硬传播 / 软传播；各自无锚点 / 同一组锚点 | 同一 affinity 图、候选标签、初始化和输出处理 | 收益来自软归属还是锚点；无锚点软传播须记录坍缩，不能假设它天然可用 |
| 硬归属混合模型 / 软责任混合模型 | 同一新特征、候选 bin、种子和参数预算 | 显式分布模型内部，保留归属不确定性是否有增益 |
| LPA 初始化 / 独立特征或 SCG 种子初始化 | 同一后续混合模型和候选 bin，并对齐初始成分数或单独报告其影响 | LPA 是否把后续模型带入难以逃离的初始划分 |
| 图支持候选 / 图支持加独立 bin 特征近邻 | 同一模型、初始化和总候选预算 | 主要限制是否是原图到不了正确 bin |
| 多视图伪核心 / 加入预计算 marker 约束 | 其余完全相同，区分机制计时与含 marker 的总计时 | 是否缺少生物学负证据，而非单纯优化器不足 |

先做能区分原因的少量固定配置；不在三套 gold 上搜索大量组合再选择赢家。特别是“软传播”一项，不能只给新方法更好的 seed 再声称证明了软化有效；初始化对照若无法对齐成分数，也应如实承认混杂。

每项先冻结算法规则再完整报告三套，包含失败结果；不能给三个数据集各挑一个获胜模式。Gold 只参与最后评估和离线归因，不进入训练、阈值、K、模型轮次或运行时触发条件。用于训练的伪标签、片段独立性和 chimera 风险需在方法解释中如实说明。

最终验收应逐套严格超过同协议 MetaCAT，而不是三套 HQ 加总超过；351/90/43 只是对冻结 v1.0.6 结果的最低目标。同时报告独立 HQ genome 数、MQ、bp 加权 precision、完整度/recall 和已分箱 bp，防止通过大量丢弃难例制造更好看的单个数字。不要将不同平均方式的 precision 与 recall 直接拼成 F1。

质量通过后，再用相同机器、线程、输入和明确的缓存状态交替重复基线/新方案，比较从已有 BAM 起算的总耗时与峰值 RSS，逐套检查总耗时是否 <=2 倍，并争取约 1.5 倍。特征提取、校准、索引、训练、marker 和所有预处理都应计入；缓存尾部消融只用于机制分析。不要只报告三套平均时间或把预计算视作免费。当前新增诊断没有产生新的端到端性能结果，也没有证明任何提案能超过 MetaCAT。

复算本报告的新增 HQ 缺口分类：

```bash
python docs/architecture-review-20261030/audit_hq_gap.py
```

若数据迁移，可传 `--workspace` 和 `--gold-root`；脚本会验证 gold 与历史 input identity 的 SHA-256 一致。原始外部参考只下载到临时目录，没有在本仓库安装或执行第三方训练程序。
