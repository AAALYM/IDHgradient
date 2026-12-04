"""Render the Chinese analysis report from saved patient-level results."""

from datetime import datetime
from pathlib import Path
import json

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
RESULT = HERE / "results"
Q = .05  # Notebook 003 significance convention.


def read(name):
    return pd.read_csv(RESULT / f"{name}.csv")


def signed(number, scale=100):
    return "—" if pd.isna(number) else f"{number*scale:+.2f}"


def table(lines, heads, values):
    lines.extend(["", "| " + " | ".join(heads) + " |",
                  "| " + " | ".join(["---"] * len(heads)) + " |"])
    for row in values:
        lines.append("| " + " | ".join(str(v).replace("|", "／") for v in row) + " |")
    lines.append("")


def same_direction(a, b):
    return np.isfinite(a) and np.isfinite(b) and a*b > 0


def run():
    selection = json.loads((HERE / "selected_k.json").read_text())
    k = selection["k"]
    env = json.loads((HERE / "environment_main.json").read_text())
    times = pd.read_csv(HERE / "cell_audit.csv", usecols=["patient", "TrajectoryPath", "cnv_supported"])
    clin = pd.read_csv(HERE / "patient_audit.csv")
    discovery = pd.read_csv(HERE / "fits/balanced_1/discovery_contribution.csv").groupby("patient").n_fit.sum()
    g, p, loo = [read(name) for name in ("grade_associations", "paired_branches", "grade_fixed_spectra_LOO")]
    enrich, top, technical = [read(name) for name in ("program_enrichment", "top30_genes", "program_technical_state_summary")]
    pat = read("patient_segment_programs")
    s = p.query("scope=='all' and metric=='usage' and threshold==30").set_index("program")
    c = p.query("scope=='CNV supported' and metric=='usage' and threshold==30").set_index("program")
    pcs = p.query("scope=='all' and metric=='independent score' and threshold==30").set_index("program")
    sensitivity = read("sampling_adjacent_paired").query("scope=='all' and metric=='usage' and threshold==30")
    out = [
        "# 胶质瘤分支表达程序与临床分级",
        "",
        f"暂时结果。报告时间 {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %z}。",
        "",
        "一个表达程序是一组经常一起出现的基因。可以先问两条枝上的细胞常用哪些基因组合，再问不同临床分级的患者，在同一条枝上是否也有差别。",
        "",
        "## 已有支持",
        "",
        f"纳入原树的 {len(times):,} 个候选肿瘤细胞和 {len(clin)} 位患者，每位一份标本。共享主干、Leaf 70、Leaf 102 分别有 "
        + "、".join(f"{times.TrajectoryPath.eq(x).sum():,}" for x in ["Shared trunk", "Leaf 70", "Leaf 102"])
        + f" 个细胞，每段均覆盖 {len(clin)} 位患者。主分析保留 {int(times.cnv_supported.sum()):,} 个 RNA 推断拷贝数异常支持细胞和 "
        + f"{int((~times.cnv_supported).sum()):,} 个标签不确定细胞。现有 DDRTree 的根、分岔和排序沿用记录本。",
        "",
        f"首次发现抽样包含 {discovery.sum():,} 个细胞，单患者贡献 {discovery.min()}–{discovery.max()} 个。"
        f"按患者设上限、在患者内按三段分配配额，保留非空的稀有段。主模型得到 {k} 个程序。"
        f"相邻 K 为 {'、'.join(map(str, selection['adjacent']))}，两次独立抽样也参与决定 K。三个依据为重复分解的一致性、重建误差的拐点和独立抽样能找回相同程序的程度。Grade 没有进入选 K 的计算。",
    ]
    table(out, ["临床分级", "原发", "复发", "合计"],
          [(grade, (sub.PR_Status=="Primary").sum(), (sub.PR_Status=="Recurrent").sum(), len(sub))
           for grade, sub in clin.groupby("Grade_2021")])

    out += ["### 分支身份与跨支活动", "",
            f"每人两支均至少 {int(s.iloc[0].threshold)} 个细胞时，主分析可配对 {int(s.iloc[0].n)} 位患者，"
            f"CNV 支持子集可配对 {int(c.iloc[0].n)} 位。表中正值表示 Leaf 102 的程序占比较高。独立评分是程序基因表达减去表达水平相近的对照基因。",
            "富集条目是基因名单的对应线索，部分主题可同时出现。"]
    best = enrich.query("n_overlap > 0").sort_values(["q", "p", "n_overlap"], ascending=[True, True, False])
    out_rows = []
    for prog, row in s.iterrows():
        genes = "、".join(top.loc[top.program.eq(prog), "gene"].head(3))
        curated = best[(best.program == prog) & best.library.isin(["CARE IDHmut", "Tang IDHmut"])]
        term = "；".join(curated.query("q < @Q").drop_duplicates("library").term.head(2))
        pathways = best[(best.program == prog) & best.library.isin(["Hallmark", "Reactome", "GO BP"])]
        path = "；".join(pathways.query("q < @Q").drop_duplicates("library").term.head(2))
        other = sensitivity[sensitivity.program.eq(prog)]
        preserved = sum(same_direction(row.effect, e) for e in other.effect)
        out_rows.append((prog, genes, term or "—", path or "—",
                         signed(row.effect), f"{row.q:.3g}", signed(c.loc[prog, "effect"]),
                         signed(pcs.loc[prog, "effect"], 1), f"{preserved}/{len(other)}"))
    table(out, ["程序", "靠前基因", "IDHmut 作者程序", "富集条目", "双支差（百分点）", "FDR",
                "CNV 双支差", "表达分双支差", "重抽样／邻 K 同向"], out_rows)

    supported = [prog for prog, row in s.iterrows() if row.q < Q
                 and same_direction(row.effect, c.loc[prog, "effect"])
                 and same_direction(row.effect, pcs.loc[prog, "effect"])]
    out += [
        "同时满足主配对多重校正且 CNV 子集和独立表达分均同向的程序为 "
        + ("、".join(supported) if supported else "无") + "。这里的分支身份指某组基因在一条枝更常共同表达。",
    ]
    # Interpret this observed fit using the combined marker, pathway and branch evidence.
    if top.groupby("program").gene.first().to_dict() == {
        "P1": "PPP1R14B", "P2": "NTRK2", "P3": "SRGN", "P4": "B2M", "P5": "UBE2C", "P6": "CFH"
    }:
        out += [
            "",
            "- **最清楚的分支身份差**是 Leaf 70 的 P1 和 Leaf 102 的 P2。P1 对应少突胶质前体样表达，同时含线粒体和核糖体信号。P2 对应星形胶质样表达，和多个已发表程序重叠。",
            "- **Leaf 102 的附加状态**包括 P4 干扰素应答和抗原呈递、P6 细胞外基质。P4 的多个基因位于同一条 6 号染色体区域，P6 也可能有肿瘤周围间质细胞信号。两者均有 CNV 子集同向结果，具体来自哪类细胞仍需区别。",
            "- **跨支低占比活动**中，P5 是细胞周期程序，在两支平均占比接近，主干更高。P3 含补体和髓系样基因，也主要见于主干。候选细胞中的 P3 信号可能涉及肿瘤细胞自身表达、周围免疫细胞 RNA 或混合细胞。",
            "",
        ]
    shared = pat.query("scope=='all' and metric=='independent score' and n_cells>=30")
    shared = shared[shared.TrajectoryPath.isin(["Leaf 70", "Leaf 102"])].pivot(
        index=["patient", "program"], columns="TrajectoryPath", values="mean").dropna()
    if not shared.empty:
        shared["both_above_reference"] = shared.gt(0).all(axis=1)
        activity = shared.groupby("program").both_above_reference.agg(["sum", "size"])
        out += ["同一患者两支的平均独立表达分都高于对照基因的计数为 "
                + "、".join(f"{prog} {int(row['sum'])}/{int(row['size'])}" for prog, row in activity.iterrows())
                + "。独立评分对 P5 在多数患者双支都高表达的支持有限。P1 和 P2 的评分在双支广泛可见，同时两支间的平均强度差较大。"]

    out += ["", "### 患者分支组成", "",
            "每位患者只贡献一个比例。效应为 G4 减 G2。含主干分母回答所有候选细胞有多少进入某支。双支分母回答分岔后两支如何分配，两个比例互补。"]
    comp = g.query("scope=='all' and family=='A composition'")
    table(out, ["分支与分母", "G2／G4", "差（百分点）", "95% 区间", "FDR", "同原发复发层效应"],
          [(r.feature, f"{r.n_g2}/{r.n_g4}", signed(r.effect),
            f"{signed(r.ci_low)} 至 {signed(r.ci_high)}", f"{r.q:.3g}", signed(r.pr_effect))
           for r in comp.itertuples()])

    out += ["## 探索性", "", "### 同一分支内的 Grade 关联",
            "",
            "主对比为 WHO 2021 临床 G4 与 G2。G3 的患者数少，分组描述见表，未拟合单调分级趋势。"
            "两条枝内分别估计差值。另用每位患者的 Leaf 102 − Leaf 70 程序占比差，查看两枝的 Grade 关联是否不同。",
            ""]
    primary = g.query("scope=='all' and metric=='usage' and threshold==30")
    candidates = primary.query("q < @Q")
    for family, sub in primary.groupby("family"):
        chosen = sub.query("q < @Q")
        min_row = sub.sort_values("p").iloc[0]
        lo, hi = sub.n_g2.min(), sub.n_g4.min()
        text = (f"- {family.replace('B within branch','分支内').replace('C branch difference','两支效应差')}。"
                f"最少覆盖 G2 {lo} 位、G4 {hi} 位。{len(chosen)} 项通过多重校正。"
                f"原始置换 P 最低的是 {min_row.feature}，差 {signed(min_row.effect)} 个百分点"
                f"（95% 区间 {signed(min_row.ci_low)} 至 {signed(min_row.ci_high)}，FDR {min_row.q:.3g}）。")
        out.append(text)
    shown = candidates if len(candidates) else primary.loc[primary.groupby("family").p.idxmin()]
    robust_rows = []
    for r in shown.itertuples():
        subgroup = g[(g.family == r.family) & (g.feature == r.feature) & (g.threshold == 30)]
        cnv = subgroup.query("scope=='CNV supported' and metric=='usage'").iloc[0]
        score = subgroup.query("scope=='all' and metric=='independent score'").iloc[0]
        loo_values = loo[(loo.family == r.family) & (loo.feature == r.feature) &
                         (loo.scope == r.scope) & (loo.metric == r.metric) & (loo.threshold == r.threshold)]
        robust_rows.append((r.feature, f"{r.n_g2}/{r.n_g4}", signed(r.effect), f"{r.q:.3g}",
                            f"{signed(cnv.effect)}（{cnv.q:.3g}）",
                            f"{signed(score.effect, 1)}（{score.q:.3g}）",
                            f"{signed(r.pr_effect)}（{r.pr_q:.3g}）",
                            f"{sum(same_direction(r.effect,e) for e in loo_values.effect)}/{len(loo_values)}"))
    table(out, ["程序与比较", "G2／G4", "差（百分点）", "FDR", "CNV 差（FDR）", "独立表达分差（FDR）",
                "原发复发分层差（FDR）", "逐一拿掉患者仍同向"], robust_rows)
    strongest = primary.query("family == 'B within branch'").sort_values("p").iloc[0]
    alternate_grade = read("sampling_adjacent_grade").query("threshold == 30")
    repeated_effects = alternate_grade.loc[alternate_grade.feature.eq(strongest.feature), "effect"]
    if len(repeated_effects):
        program, segment = (piece.strip() for piece in strongest.feature.split("|", 1))
        out += [
            f"{segment} 的 {program} 是主分析原始置换 P 最低的分支内线索。"
            f"两个独立抽样和相邻 K 匹配谱中的分级差为 {signed(repeated_effects.min())} 至 "
            f"{signed(repeated_effects.max())} 个百分点。方向复现应结合 CNV 子集与独立评分的较弱证据解读。",
        ]
    out += [
        "按原发复发分层的复核，只在同一层同时有 G2 与 G4 时交换分级标签。多数 G2 为原发，多数 G4 为复发，且部分分支组合的覆盖更小。P633、P658、P778 按两份临床表均归入 G4。",
        "",
        "### 拟时序与技术关联",
        "",
        "拟时序是按原树上的位置给细胞排序。每位患者在各段内分成等秩十分位，图上对患者等权。现有记录本中患者校正前后的患者内排序相关中位数为 −0.043，Grade 2 参与定根且根对患者权重敏感。原树和校正树的用量关联分表保存。",
    ]
    trend = read("corrected_tree_patient_trends").query("scope == 'all'").dropna(subset="rho")
    median = trend.groupby(["TrajectoryPath", "program"]).rho.median().rename("median").reset_index()
    median = median.loc[median["median"].abs().groupby(median.TrajectoryPath).idxmax()]
    trend_rows = []
    for r in median.itertuples():
        detail = trend[(trend.TrajectoryPath == r.TrajectoryPath) & (trend.program == r.program)]
        trend_rows.append((r.TrajectoryPath, r.program, f"{r.median:+.2f}",
                           f"{sum(same_direction(r.median, x) for x in detail.rho)}/{len(detail)}"))
    table(out, ["轨迹段", "秩关联绝对值最大的程序", "患者内中位秩相关", "与中位方向一致的患者"],
          trend_rows)
    qc = technical[technical.covariate.isin(["umi", "genes_detected", "cnv_burden"])].copy()
    qc["abs"] = qc["median"].abs()
    qc = qc.sort_values("abs", ascending=False).drop_duplicates("covariate")
    out += ["测序深度、检出基因数和 CNV 负荷与程序用量关联的最大患者内中位秩相关分别为 "
            + "、".join(f"{r.covariate} {r.program} {r.median:+.2f}" for r in qc.itertuples())
            + "。染色体区域、应激以及可能的技术信号结合富集表解读。"]
    contribution = read("patient_program_contribution")
    concentrated = contribution.loc[contribution.fraction_of_program_coefficients.idxmax()]
    out += [
        f"程序系数最集中于单名患者的是 {concentrated.program}。{concentrated.patient} 约占该程序全队列拟合系数总量的 "
        f"{concentrated.fraction_of_program_coefficients:.1%}，其细胞约占队列的 {concentrated.fraction_of_cells:.1%}。"
        "患者内配对时仍按每位一票计算。",
    ]
    chrom = best.query("library=='Chromosome bands' and q < @Q").drop_duplicates("program")
    stress = best[best.term.str.contains("STRESS|HYPOXIA|APOPTOSIS|INTERFERON|HEAT", case=False)].query("q < @Q")
    stress = stress.drop_duplicates("program")
    out += [
        "染色体条带富集程序与最靠前条带为 "
        + ("、".join(f"{r.program} {r.term}" for r in chrom.itertuples()) or "无通过校正的条带") + "。",
        "应激、低氧、凋亡或干扰素相关条目为 "
        + ("、".join(f"{r.program} {r.term}" for r in stress.itertuples()) or "无通过校正的条目") + "。",
    ]
    rank = read("candidate_gene_ranks").sort_values("rank").drop_duplicates("gene")
    out += ["CCS、FSTL4 等既有候选只供对照。其最佳匹配的程序内基因名次为 "
            + "、".join(f"{r.gene} {r.program} 第 {int(r.rank)} 名" for r in rank.itertuples())
            + "。既有 RNA 与蛋白来自同一队列。"]

    out += ["", "### 拿掉一位患者重新找程序"]
    if (RESULT / "rediscovery_LOO_matches.csv").exists():
        re = read("rediscovery_LOO_matches")
        q = re.groupby("reference").cosine.agg(["median", "min"])
        agreement = read("rediscovery_LOO_held_out_agreement")
        agreement = agreement[agreement.TrajectoryPath.eq("All segments")].groupby("program").rho.median()
        out += ["", f"共完成 {re.run.nunique()} 次，每次拿掉一位患者，保留其余患者首轮抽到的细胞，重新选基因并拟合，然后把该患者投射到新谱。"
                "余弦相似度越接近 1，两次学出程序的基因权重形状越接近。与固定谱只重算 Grade 的检查分别保存。"]
        table(out, ["主程序", "匹配中位相似度", "最低相似度", "持出细胞用量的中位秩相关"],
              [(f"P{i}", f"{r['median']:.3f}", f"{r['min']:.3f}", f"{agreement.loc[f'P{i}']:.3f}")
               for i, r in q.iterrows()])
        weakest = re.loc[re.cosine.idxmin()]
        omitted = weakest.run.removeprefix("exclude_")
        out += [f"最弱的一次匹配为拿掉 {omitted} 后的 P{weakest.reference}"
                f"（相似度 {weakest.cosine:.3f}）。该程序的感兴趣分支差与谱的留一敏感性应一并解读。"]
    else:
        out += ["", "重新发现及其持出患者投射尚未写出。上面的逐一拿掉患者结果使用固定程序谱。"]

    out += [
        "## 无法区分",
        "",
        "- 分支表达差可来自谱系样状态、应激、细胞活动差异或患者的肿瘤组成。CNV 推断来自同一份 RNA 测量，低 CNV 的细胞身份仍不确定。",
        "- 患者数量决定 Grade 关联的证据强度。复发、分级及样本间差异在本队列重叠。分区内细胞再多，每位患者仍只算一份独立重复。",
        "- 各程序相对用量加总为 100%，此消彼长。独立表达分给出程序基因相对于对照的表达变化，绝对 RNA 量仍无法估计。",
        "- 横断面排序的方向、真实谱系方向与驱动机制无法由此区分。",
        "",
        "## 口径和复现",
        "",
        f"- cNMF {env['versions']['cnmf']}。从原始 RNA counts 开始。原版先按计数基因非中心化方差缩放分解，另生成深度标准化 TPM（每百万计数），再扩展全基因谱并以 TPM 方差缩放固定谱重拟合 usage。TPM 在这里按核内 UMI 总数归一化。全细胞投射沿用发现集缩放。",
        "- 高变基因是表达起伏较大的基因。按记录本 002，在每次发现集按患者分层选 2,000 个，保留周期等功能基因。抽样按最大余数分配，非空段设一个名额的覆盖下限。共同因子用 Hungarian 一对一匹配，比较共有高变基因上的 TPM 权重余弦相似度。",
        f"- K 范围来自任务书。主扫描每 K {env['main_repeats']} 次，独立抽样及留一重发现每 K {env['support_repeats']} 次，采用官方示例的重复数。求解 {env['max_iter']} 轮上限引用原论文。密度过滤 {env['density_threshold']} 和邻居比例 0.30 为官方默认。K 扫描轮廓与误差按官方不做过滤的模式计算，选定谱用官方过滤结果。误差拐点使用标准化误差离端点连线的距离。复现指标结合基因权重重现与每段跨患者程序排序重现，三项标准等权秩和。上游后端是 CPU，稀疏和稠密计时后选用较快的存储，同一非负目标函数。运行版本和种子见环境文件。",
        "- 两支比较以患者等权配对，平均用量为主指标。原始分级关联使用精确的分级标签置换，配对使用精确符号置换。置信区间为患者尺度的 Welch 或配对 t 区间。BH FDR 是对同时做很多次比较的校正。分别按组成、分支内（两支所有程序合并）、两支差以及配对程序校正。原发复发分层置换单独校正。",
        "- 各支至少 30 个细胞为主要口径，20 为敏感性。相同门槛也用于分支内 Grade；组成保留所有有分母的患者。阳性用量比例未设阈值。独立表达评分使用 Scanpy 标准函数的匹配对照基因。",
        "- GO BP 是基因功能分类，Reactome 是反应通路，Hallmark 是整理后的典型活动基因集。它们来自 MSigDB 2026.2.Hs。另用同版染色体条带、CARE 补表 4 和本队列作者 Tang 的图 3 标记面板。用全基因谱覆盖的基因做背景，以 top30 作超几何检验，分库对全部程序和条目作 BH 校正。散点以患者为点，曲线阴影为患者间均值的标准误。",
        "",
        "### 名词",
        "",
        "- RNA 是细胞表达基因时产生的分子。UMI 是去掉扩增重复后用来数 RNA 分子的标签。CNV 是拷贝数变异，指 DNA 某片段多了或少了。本项目根据 RNA 间接推断。",
        "- DDRTree 用一棵低维树表示细胞表达相似度。cNMF 反复把表达矩阵拆成非负的基因权重与程序用量，再合并相似分解。K 是拆出的程序个数。轮廓分数衡量重复所得成分是否扎堆且彼此分开。",
        "- Grade 是临床肿瘤分级，WHO 指世界卫生组织。IDHmut 指带异柠檬酸脱氢酶突变的肿瘤。OC-like 像少突胶质细胞，OPC-like 像少突胶质前体，AC-like 像星形胶质细胞，MES-like 像间质样表达状态，NPC-like 像神经祖细胞。增殖程序是与细胞分裂有关的一组基因。",
        "- 干扰素是免疫信号。HLA 是帮助细胞展示抗原片段的一组基因。补体是参与免疫防御的一组蛋白。髓系细胞包括小胶质细胞与巨噬细胞等。细胞外基质是细胞周围的支撑成分。",
        "- 置信区间显示按该统计模型估计差值的不确定范围。置换检验通过交换标签估计观察到这类差值的机会。秩相关比较两种排序是否相似。超几何检验评估两份基因名单意外重叠的可能性。",
        "",
        "运行顺序见 [复现说明](METHODS.md)。主表见 [分支配对](results/paired_branches.csv)、"
        "[Grade](results/grade_associations.csv)、[患者分段](results/patient_segment_programs.csv)、"
        "[逐细胞程序用量](results/all_cell_usage.csv.gz) 和 [程序基因权重](results/program_gene_weights.csv)。",
        "",
        "图见 [K 扫描](results/k_selection.png)、[三段用量](results/segment_usage_heatmap.png)、"
        "[分支组成](results/patient_branch_composition.png)、[分级散点](results/patient_grade_programs.png)、"
        "[拟时序曲线](results/patient_pseudotime_programs.png)、[CNV 配对复核](results/cnv_branch_sensitivity.png)"
        " 和 [CNV 分级复核](results/cnv_grade_sensitivity.png)。",
    ]
    if "ConvergenceWarning" in (HERE / "primary.log").read_text(encoding="utf-8", errors="replace"):
        out.insert(out.index("### 名词") - 1,
                   "- 主扫描中部分原生求解达到论文规定的迭代上限。重复谱、重抽样、相邻 K 和逐患者重发现提供了额外核对。")
    (HERE / "中文报告.md").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    run()
