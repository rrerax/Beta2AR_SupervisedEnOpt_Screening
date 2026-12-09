"""Embed the figures into the HTML files and write them to the delivery folder.

The HTML files were written as text and tables only, which reads well but hides the
shape of every result. This inserts a figure at each section that has one, and
base64-encodes the PNG so each page stays a single portable file: the delivery
folder needs no sibling asset directory and the pages survive being emailed.

Each figure carries a caption naming the file its numbers came from, so a reader can
check a panel without trusting the drawing.

Usage:
    python embed_figures.py --figures figures --out "D:/桌面2/project v3/files"
"""

from __future__ import annotations

import argparse
import base64
import re
from pathlib import Path

B2 = Path(r"D:/repositories/Beta2AR_SupervisedEnOpt_Screening")
DOCS = B2 / "docs"

FIGURE_CSS = """
/* figures */
figure{margin:24px 0 26px;padding:0}
figure img{width:100%;height:auto;display:block;border:1px solid var(--rule);border-radius:4px;background:#fff}
figcaption{font-size:12.2px;color:var(--muted);line-height:1.55;margin-top:8px;padding-left:2px}
figcaption b{color:var(--ink);font-weight:600}
.srcline{font-family:var(--mono);font-size:11.2px;color:var(--faint);word-break:break-all}
"""


def b64(p: Path) -> str:
    return base64.b64encode(p.read_bytes()).decode("ascii")


def fig_block(png: Path, title: str, caption: str, source: str) -> str:
    data = b64(png)
    return (
        '<figure>\n'
        f'  <img src="data:image/png;base64,{data}" alt="{title}">\n'
        f'  <figcaption><b>{title}</b> — {caption}<br>'
        f'<span class="srcline">来源：{source}</span></figcaption>\n'
        '</figure>\n'
    )


def inject(html: str, marker: str, block: str) -> str:
    """Insert block immediately before the element containing marker."""
    i = html.find(marker)
    if i < 0:
        raise SystemExit(f"marker not found: {marker!r}")
    # walk back to the start of the enclosing tag so the figure sits outside it
    j = html.rfind("<", 0, i)
    return html[:j] + block + html[j:]


def add_css(html: str) -> str:
    if "/* figures */" in html:
        return html
    k = html.rfind("</style>")
    return html[:k] + FIGURE_CSS + html[k:]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--figures", type=Path, default=Path("figures"))
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    F = args.figures
    args.out.mkdir(parents=True, exist_ok=True)

    def source(name: str, alt: str | None = None) -> Path:
        """Prefer the repository copy, fall back to the delivery folder.

        One of these files has been moved out of docs into the delivery folder, so a
        hard-coded path would break the next time either side is tidied.
        """
        for cand in (DOCS / name, args.out / name, args.out / alt if alt else None):
            if cand and cand.exists():
                return cand
        raise SystemExit(f"source not found for {name}")

    # ---------------------------------------------------------------- overview
    p = source("projects_2026_overview.html")
    h = p.read_text(encoding="utf-8")

    h = inject(h, "<h2>1 · FtsZ", fig_block(
        F / "fig01_ftsz.png",
        "图 1 · FtsZ 重构：同一套方法，两个口袋，三倍的分辨率",
        "左：旧工作簿分数 vs 重跑分数，虚线为恒等线。右：两个口袋各自的分数跨度。"
        "合并 Spearman ρ = 0.737 说明重建是忠实的；但 BP1 跨度约 1.1 kcal/mol、"
        "BP2 约 3.1，说明<b>可分辨性依赖于口袋，而不只依赖于化合物</b>。",
        "vina_rerun_unique_structures.csv · vina_rerun_correlations.csv"))

    h = inject(h, "<h2>2 · 火鸡", fig_block(
        F / "fig02_turkey_md.png",
        "图 2 · 同一条氢键，三个重复，三种占据率",
        "橙色虚线是生产之前写定的持续判据（≥0.20 且在至少两个重复中成立）。"
        "胺–Asp121 从 0.33 到 0.61，差近一倍；OAB–Ser211 在第三个重复里只有 <b>0.004</b>，"
        "仅因为「三取二」才仍然算持续。桥接水全部低于 0.06，未通过。",
        "contact_result.json · README.md"))

    h = inject(h, "<h2>3 · β2-AR 系综对接", fig_block(
        F / "fig03_beta2_october.png",
        "图 3 · 一个构象追平了五个，一个描述符追平了 15 万次对接",
        "左：五个构象各自单独排序，以及五构象均值。4LDE 单独 0.725，均值 0.719。"
        "右：同一个池上，<b>Crippen logP 单独就有 0.738</b>，与五构象均值相同、"
        "三描述符模型更高。这就是「对接赢了」这句话在归因上为空的原因。",
        "conformation_contribution.csv · single_property_full_pool.json"))

    h = inject(h, "<h2>4 · β2-AR 基准有效性", fig_block(
        F / "fig04_beta2_december.png",
        "图 4 · 可评估的池子上，判定是明确的失败",
        "左：203 活性 / 993 阴性，1,196 个分子。误差棒是 AUROC 标准误。"
        "右：规则逐条应用的结果。<b>描述符基线低于随机（0.431）</b>，"
        "所以「打赢描述符」在该池上不构成能力证据；唯一有信息量的比较是 4LDE，而那一条输了。",
        "library_matched_metrics_seed42.csv"))

    # the two pilot figures, both belonging to section 5
    h = inject(h, "<h2>5 · β2-AR 接触特征与采购面板", fig_block(
        F / "fig05_pilot_collapse.png",
        "图 5 · 预注册通过，然后被自己的归因检查推翻",
        "左：灰色是全池 200 个分子的结果，蓝色是只保留 154 个带碱性胺的分子的结果。"
        "在匹配子集上，<b>44 个接触特征与五个对接分数都是 0.7685</b>——"
        "两个不同的输入、两个不同的分类器，落在同一个小数点后四位。"
        "右：混杂本身。100 个活性全部带碱性胺，100 个阴性只有 54 个，"
        "仅这一个配体侧属性就有 AUROC 0.711。",
        "pilot_verdict.json · pilot_amine_matched_baselines.csv"))

    h = inject(h, "<h3>B · Pilot：预注册的「换输入」检验", fig_block(
        F / "fig06_attribution.png",
        "图 6 · 44 个特征里，去掉 29 个会让模型变好或不变",
        "左：逐个移除特征的代价，按升序排列；红色表示移除后 AUROC <b>上升</b>。"
        "贡献最大的不是任何残基接触，而是 <code>hydrophobic_fraction</code>（+0.045）——"
        "恰好也是让跨库迁移失败的那一个特征。"
        "右：按残基分组的最强 ANOVA F。<b>PHE290 排第二，却从未进过手工挑选的名单</b>；"
        "TRP109 的 F = 0.40，没有信号却带着非零模型权重。",
        "pilot_attribution_loo.csv · pilot_attribution_f.csv"))

    h = inject(h, "<h2>6 · 贯穿四个项目的一条线", fig_block(
        F / "fig07_pattern.png",
        "图 7 · 四个项目、四种方法、四个尺度，同一个失效模式",
        "每一行是一个项目：左端是它<b>想</b>测的东西，右端是它<b>实际</b>测到的东西，"
        "红色条的长度是混杂所能解释的比例。FtsZ 是口袋松紧、火鸡是采样波动、"
        "十月是亲脂性、十二月底是「有没有碱性胺」。<b>这些比例来自各项目自己的报告，"
        "不是重新计算的估计量</b>，读的时候应把它当作示意，而不是精确的方差分解。",
        "由本文件前述各节的数字汇总；比例见各项目小节"))
    h = add_css(h)

    # ---------------------------------------------------------------- panel
    p2 = source("purchase_panel_2026-12-08.html")
    h2 = p2.read_text(encoding="utf-8")
    h2 = inject(h2, "<h2>2 · 为什么换库", fig_block(
        F / "fig08_panel.png",
        "图 8 · 从目录到一条可检验的结构主张",
        "左（对数轴）：14,586 个已打分分子 → 1,713 通过化学筛选 → 50 个面板 → "
        "<b>2 个在同一 pose 里凑齐完整激动剂三联体</b>。"
        "右：50 个分子各自在几个构象里接触 Asp113、加上一个丝氨酸、或凑齐三联体。"
        "绿色柱只有一个高度为 3 的分子，就是 Z46204314。",
        "panel_mechanism.csv"))
    h2 = add_css(h2)

    # ---------------------------------------------------------------- prior art
    p3 = source("prior_art_pose_ml_2026-12-08.html", "artical review_ml_2026-12-08.html")
    h3 = p3.read_text(encoding="utf-8")
    h3 = inject(h3, "<h2>2 · 五个仓库", fig_block(
        F / "fig10_prior_art.png",
        "图 9 · 五个仓库各自解决哪个问题",
        "深色格 = 该项目在这一列上有直接方法，并且<b>本仓库已经采用</b>；浅色格 = 该项目讨论过但没有现成实现。"
        "空白处是两者都没有覆盖的：<b>跨库迁移</b>（左数第五列）只有 InteractionOCSVM 触及，"
        "而它靠的是绕开训练集，不是解决迁移。",
        "各仓库 README 与论文摘要，逐条核对"))
    h3 = add_css(h3)

    # ---------------------------------------------------------------- zotero
    p4 = source("zotero_library_2026-12-09.html")
    h4 = p4.read_text(encoding="utf-8")
    h4 = inject(h4, "<h2>簇 0", fig_block(
        F / "fig09_zotero.png",
        "图 10 · 库的时间跨度，与它覆盖的方向",
        "左：1894 到 2024，三十篇论文落在十一个十年里——时间跨度本身就是一条论点，"
        "即同一个模型被反复修正的历史。右：按主题计数。"
        "<b>方法类（系综、打分、ML、生成）共 25 篇，而基准有效性只有 3 篇</b>，"
        "而过去两个月的工作全部落在那一行。",
        "zotero_items.csv"))
    h4 = add_css(h4)

    for name, content in (
        ("projects_2026_overview.html", h),
        ("purchase_panel_2026-12-08.html", h2),
        ("prior_art_pose_ml_2026-12-08.html", h3),
        ("zotero_library_2026-12-09.html", h4),
    ):
        dst = args.out / name
        dst.write_text(content, encoding="utf-8")
        print(f"{name:40s} {dst.stat().st_size/1024:7.1f} KB")


if __name__ == "__main__":
    main()
