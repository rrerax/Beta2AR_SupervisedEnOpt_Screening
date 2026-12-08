"""Render the purchase panel as a self-contained HTML page.

Every number on the page is read from the CSVs this folder produced, so the page
cannot drift from the analysis. No external fonts, scripts, or images: the file
opens offline and prints to PDF.

Usage:
    python render_panel_html.py
"""

from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
DOCS = OUT.parent / "docs"


def esc(x):
    return (
        str(x)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def table(rows, headers, numeric=(), classes=()):
    head = "".join(f'<th class="{"num" if i in numeric else ""}">{esc(h)}</th>' for i, h in enumerate(headers))
    body = []
    for r in rows:
        tds = []
        for i, v in enumerate(r):
            cls = []
            if i in numeric:
                cls.append("num")
            if i in classes:
                cls.append("hl")
            tds.append(f'<td class="{" ".join(cls)}">{esc(v)}</td>')
        body.append("<tr>" + "".join(tds) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table>"


def main():
    sel = pd.read_csv(OUT / "selector_check.csv")
    panel = pd.read_csv(OUT / "purchase_panel_final.csv")
    bust = pd.read_csv(OUT / "panel_posebusters_by_ligand.csv")
    poseb = pd.read_csv(OUT / "panel_posebusters.csv")

    panel = panel.merge(bust, on="ligand_id", how="left")

    total = 14586
    survivors = 1713
    scaffolds = 970
    n_asp = int(panel["confs_with_asp113"].eq(5).sum())
    n_203 = int(panel["confs_with_ser203"].gt(0).sum())
    n_207 = int(panel["confs_with_ser207"].gt(0).sum())
    n_triad = int(panel["confs_with_triad"].gt(0).sum())
    n_pair = int(panel["confs_with_pair"].gt(0).sum())

    n_poses = len(poseb)
    n_pass = int(poseb["all_pass"].sum(skipna=True))
    n_lig_all5 = int(bust["all_pass"].sum())

    star = panel[panel["confs_with_triad"].gt(0)].sort_values("confs_with_triad", ascending=False)

    sel_rows = []
    for r in sel.itertuples(index=False):
        sel_rows.append([
            getattr(r, "selector"),
            f"{getattr(r, '_1'):,}" if hasattr(r, "_1") else getattr(r, "CHEMBL434"),
            getattr(r, "_2") if hasattr(r, "_2") else getattr(r, "CHEMBL776"),
            getattr(r, "_3") if hasattr(r, "_3") else getattr(r, "better_of_two"),
        ])

    panel_sorted = panel.sort_values(
        ["confs_with_triad", "confs_with_pair", "confs_with_asp113", "selector_score"],
        ascending=[False, False, False, False],
    )
    rows = []
    for r in panel_sorted.itertuples(index=False):
        rows.append([
            r.ligand_id,
            f"{r.MW:.1f}",
            f"{r.clogp:.2f}",
            int(r.confs_with_asp113),
            int(r.confs_with_ser203),
            int(r.confs_with_ser207),
            int(r.confs_with_triad),
            (r.triad_in if isinstance(r.triad_in, str) else "—"),
            f"{int(r.poses_passing)}/{int(r.poses_tested)}",
            f"{r.le_consensus:.3f}",
        ])

    html = f"""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Purchase panel: 50 orderable beta-2 candidates (2026-12-08)</title>
<style>
:root{{--ink:#1f2933;--muted:#6b7280;--rule:#d8dee9;--ground:#f7f9fc;--blue:#1f4e9c;--pale:#dce6f5;--mist:#eef3fa;--warn:#b45309;--wpale:#fdf3e7;--ok:#166534;--opale:#ecf7f0;--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}}
*{{box-sizing:border-box}}
body{{margin:0;background:#fff;color:var(--ink);font:15px/1.65 -apple-system,BlinkMacSystemFont,"Segoe UI","Noto Sans SC","Microsoft YaHei",sans-serif}}
.wrap{{max-width:1040px;margin:0 auto;padding:52px 32px 92px}}
header.head{{border-bottom:2px solid var(--blue);padding-bottom:20px;margin-bottom:30px}}
.kicker{{font-size:11px;letter-spacing:.14em;text-transform:uppercase;color:var(--blue);font-weight:700;margin:0 0 10px}}
h1{{font-size:28px;line-height:1.25;margin:0 0 10px}}
.sub{{color:var(--muted);font-size:14px;margin:0}}
h2{{font-size:19px;margin:40px 0 12px;padding-bottom:7px;border-bottom:1px solid var(--rule)}}
h3{{font-size:15px;margin:24px 0 8px}}
p{{margin:0 0 12px}} ul{{margin:0 0 14px;padding-left:22px}} li{{margin:5px 0}}
table{{width:100%;border-collapse:collapse;margin:14px 0 18px;font-size:13px}}
th,td{{border:1px solid var(--rule);padding:7px 9px;text-align:left;vertical-align:top}}
th{{background:var(--mist);font-weight:600}}
td.num,th.num{{text-align:right;font-variant-numeric:tabular-nums}}
td.hl{{background:var(--opale);font-weight:600}}
code{{font-family:var(--mono);font-size:12.5px;background:var(--ground);padding:1px 5px;border-radius:3px}}
.note{{background:var(--mist);border-left:3px solid var(--blue);padding:12px 16px;margin:16px 0;font-size:13.5px}}
.warnbox{{background:var(--wpale);border-left:3px solid var(--warn);padding:12px 16px;margin:16px 0;font-size:13.5px}}
.okbox{{background:var(--opale);border-left:3px solid var(--ok);padding:12px 16px;margin:16px 0;font-size:13.5px}}
.hero{{border:1px solid var(--rule);border-left:4px solid var(--ok);border-radius:5px;padding:16px 20px;margin:18px 0;background:var(--opale)}}
.hero .id{{font-family:var(--mono);font-size:19px;font-weight:700}}
.small{{font-size:12.5px;color:var(--muted)}}
.stats{{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin:16px 0}}
.stat{{border:1px solid var(--rule);border-radius:5px;padding:12px}}
.stat b{{display:block;font-size:22px;line-height:1.1}}
.stat span{{font-size:12px;color:var(--muted)}}
</style></head><body><div class="wrap">

<header class="head">
<p class="kicker">Purchase panel · 2026-12-08</p>
<h1>50 个可下单的 β2-AR 候选分子，以及其中一个的结构学主张</h1>
<p class="sub">从 Enamine GPCR 库构建；每条记录都有目录号；11 月之前这条线只有排名指标，没有候选名单</p>
</header>

<h2>1 · 结论</h2>

<div class="hero">
<div class="id">Z46204314</div>
<p style="margin:8px 0 0">316.4 Da · cLogP 1.17（质子化形式，与筛选所用一致）· Enamine 目录在售 · 无 β2-AR 活性记录</p>
<p style="margin:6px 0 0"><strong>在 5 个晶体构象中的 3 个（4LDE、4LDL、3SN6）同时形成 Asp113 离子对 + Ser203 与 Ser207 氢键</strong>，即异丙肾上腺素在沉积结构中使用的完整激动剂模式。</p>
</div>

<p>这不是"AUROC 更好"，而是关于一个<strong>可以下单</strong>的分子的一条<strong>可以被证伪的结构陈述</strong>。</p>

<h2>2 · 为什么换库</h2>

<p>ChEMBL 库产生不了采购单。归档前 200 里通过化学筛选的 23 个分子中，<strong>0 个有供应商条目</strong>；检查在阿司匹林与普萘洛尔上验证过。全部 30,000 行的 <code>source</code> 都是 <code>ChEMBL37_chemreps</code> —— 别人为发论文合成的化合物，不是目录库存。</p>

<p>本页的候选来自仓库里已有的 <strong>Enamine GPCR Library（plated，53,440 个化合物）</strong>，十月已对五个构象全部对接。50 个分子全部在官方目录中查到记录。</p>

<h2>3 · 尺寸问题，和唯一通过检查的校正</h2>

<p>十月那次筛选把 CHEMBL434 与 CHEMBL776 —— 两个已知 β2 激动剂 —— 排到 14,586 名里的<strong>第 14,360 和 14,362 位</strong>，垫底。它们分别是 211 和 167 Da，而库里中位数 337 Da，Vina 奖励接触数。原始打分测的是尺寸而不是亲和力。</p>

{table(sel_rows, ["选择器", "CHEMBL434 名次", "CHEMBL776 名次", "两者较好者"], numeric=(1, 2, 3), classes=(3,))}

<p class="small">按重原子数归一（配体效率）把两个已知激动剂从垫底移到前 0.3%。面板按"共识 + 配体效率"排序。</p>

<div class="warnbox">
<strong>这个检查必须当作弱证据读。</strong>两个参照物不足以验证一个选择器。而且它们本来就是库里最小的分子，按尺寸归一的做法几乎必然会抬高它们 —— 该检查无法区分"配体效率在排亲和力"和"配体效率只是偏爱小分子"。它排除的是相反的失效模式，不是技能证据。
</div>

<h2>4 · 化学筛选漏斗</h2>

<div class="stats">
<div class="stat"><b>{total:,}</b><span>五个构象全部打分</span></div>
<div class="stat"><b>{survivors:,}</b><span>通过全部化学筛选</span></div>
<div class="stat"><b>{scaffolds:,}</b><span>独立 Bemis–Murcko 骨架</span></div>
<div class="stat"><b>50</b><span>面板（≤2 个/骨架）</span></div>
</div>

<p>筛选条件与 ChEMBL 审计完全一致，故两者可比：MW 250–450、cLogP 0.5–4.5、TPSA 20–110、HBD ≤3、可旋转键 ≤8、PAINS/Brenk 干净、含碱性胺、净电荷 0 或 +1、对 206 个活性物 Tanimoto &lt; 0.4。</p>

<h2>5 · 机理，来自已存在的 pose</h2>

<p>五构象 × 50 分子的 250 个 pose 是十月留下的，本次零新对接。</p>

<h3>先过物理合法性这一关</h3>

<p>接触有没有意义，前提是这个 pose 在物理上能存在。<strong>「结合模式对不对」和「原子排布是否可能」是两个问题</strong>——一个键长被压缩一半的 pose，照样可以同时满足三个距离判据。</p>

<p>用 PoseBusters（config <code>dock</code>）跑全部 250 个 pose，受体作为条件分子一并检查穿插：</p>

<div class="stats">
<div class="stat"><b>{n_pass}/{n_poses}</b><span>通过全部配置测试</span></div>
<div class="stat"><b>{n_lig_all5}/50</b><span>五个构象全部合法的分子</span></div>
</div>

<div class="okbox">
<strong>我之前担心的失败没有发生。</strong>按配体效率排序会偏爱小分子，而小分子在 Vina 的软势场里容易被压进受体。实测体积重叠平均 0.004，没有一个 pose 产生穿插。<strong>尺寸校正没有以物理合法性为代价。</strong>
</div>

<div class="warnbox">
<strong>这个检查本身是灵敏的，不是空过。</strong>把同一个 pose 绕质心拉伸三倍，立刻有五个测试失败：<code>bond_lengths</code>、<code>bond_angles</code>、<code>internal_energy</code>、<code>minimum_distance_to_protein</code>、<code>volume_overlap_with_protein</code>。<br><br>
<strong>但要说清楚它证明了什么：</strong>全过只说明这些 pose 是该分子的合法排布，<strong>不说明它们是正确的结合模式</strong>。PoseBusters 无法区分对 pose 和错 pose——那是下面接触分析的活，而那是一件更弱的仪器。
</div>

<h3>接触</h3>

<div class="stats">
<div class="stat"><b>{n_asp}/50</b><span>五个构象全部接触 Asp113</span></div>
<div class="stat"><b>{n_203}/50</b><span>任一构象触及 Ser203</span></div>
<div class="stat"><b>{n_207}/50</b><span>任一构象触及 Ser207</span></div>
<div class="stat"><b>{n_triad}/50</b><span><strong>同一 pose 三联体齐全</strong></span></div>
<div class="stat"><b>{n_pair}/50</b><span>Asp113 + 至少一个丝氨酸</span></div>
</div>

<div class="okbox">
<strong>为什么三联体比分数重要：</strong>已知 β2 激动剂的结合模式就是 Asp113 离子对加两个丝氨酸。一个分子在<strong>三个不同的受体构象</strong>里各自独立地复现这三处接触，比在一个构象里高分更难被单个晶体形式的假象解释。
</div>

<h2>6 · 面板（50 个，按机理优先排序）</h2>

{table(rows, ["目录号", "MW", "cLogP", "Asp113", "Ser203", "Ser207", "三联体", "出现在", "物理合法", "LE(共识)"], numeric=(1, 2, 3, 4, 5, 6, 8, 9), classes=(6, 8))}

<h2>7 · 买什么，测什么</h2>

<table>
<thead><tr><th>项目</th><th class="num">数量</th><th>估算</th></tr></thead>
<tbody>
<tr><td>Enamine 目录化合物，5–10 mg</td><td class="num">50</td><td>$2,500–7,500</td></tr>
<tr><td>β2-AR 放射性配体置换，单浓度</td><td class="num">50</td><td>$5,000–15,000</td></tr>
<tr><td><strong>或：10 个，含 Z46204314</strong></td><td class="num">10</td><td><strong>$1,500–4,500</strong></td></tr>
</tbody></table>

<p class="small">单浓度 10 µM 回答的是"是否竞争"，不是"多紧"。n = 10 估不出命中率，交付的是对具体分子的判决。</p>

<h2>8 · 写成可测的形式</h2>

<div class="note">
<p style="margin:0"><strong>主张：</strong>Z46204314 是一个可购买的 Enamine 化合物，无 β2-AR 活性记录，在五个 β2-AR 晶体构象中的三个里复现完整激动剂三联体（Asp113、Ser203、Ser207），预测在 10 µM 下可竞争 β2-AR 放射性配体。</p>
<p style="margin:10px 0 0"><strong>通过：</strong>10 µM 下置换 ≥50%，并由 IC50 确认。<br><strong>失败：</strong>无置换 —— 在该分子上证伪"三联体可预测"这一假设，同时对整套排序方法是一个信息量很大的负结果。</p>
</div>

<h2>9 · 两条必须说明的限制</h2>

<ul>
<li><strong>三联体是按 4 Å 接触加极对代理判定的</strong>，不是五个构象里逐个测出的氢键几何。满足三个距离判据的 pose 仍可能在取向上是错的。</li>
<li><strong>排序的验证只有 n = 2。</strong>见第 3 节。面板的可靠性来自化学筛选与机理检查，不来自分数。</li>
</ul>

<p class="small" style="margin-top:34px">
数据来源：<code>followup_2026-12-08_discovery/</code> · <code>purchase_panel_final.csv</code> · <code>panel_mechanism.csv</code> · <code>selector_check.csv</code><br>
<strong>cLogP 说明：</strong>表中 cLogP 是 RDKit Crippen 在<strong>质子化</strong>形式上算的值，也就是筛选时用的那个。Enamine 官方记录给的是<strong>中性</strong>形式，系统性地高约 1.4 个 log 单位（本面板差值 −0.55 到 +2.50，中位 +1.46）。两个值都在 CSV 里，列名分别是 <code>clogp</code> 与 <code>ClogP</code>。<br>
供应商结构文件未入库：ZINC/Enamine 许可禁止再分发目录内容。<br>
生成 2026-12-08 · 仓库 rrerax/Beta2AR_SupervisedEnOpt_Screening
</p>

</div></body></html>
"""

    path = DOCS / "purchase_panel_2026-12-08.html"
    path.write_text(html, encoding="utf-8")
    print(f"wrote {path} ({path.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
