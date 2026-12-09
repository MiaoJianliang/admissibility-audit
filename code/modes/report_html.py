"""Mode: report_html — render the VeriOmics workspace (light, report-centric).

Distinct from generic workspaces, but colors reference ScienceBuddy (blue #2563EB).
Shows the full flow: 画像/筛选设置 → 候选证据表（含 Jev 判断）→ 可靠性分层 → 证据缺口.
Self-contained HTML (inline CSS).

CLI:
    python -m modes.report_html --table results/judge/evidence_judged.csv
"""
from __future__ import annotations

import argparse
import html
import json
import os
import sys
from collections import Counter

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

LANES = ["robust", "sensitive", "suggestive", "fragile", "unreplicated", "unreliable"]
LANE_ZH = {"robust": "可靠", "sensitive": "敏感", "suggestive": "提示", "fragile": "脆弱", "unreplicated": "单队列", "unreliable": "不可靠"}
MODULES_ON = ["脂代谢", "非靶代谢"]
MODULES_OFF = ["缺氧", "氧化应激", "衰老", "凋亡", "炎症", "自噬", "DNA 修复", "mTOR"]

CSS = """
:root{--bg:#e7ecf5;--card:#ffffff;--line:#d8dfea;--fg:#16202e;--dim:#66717f;
--ini:#2563eb;--ini2:#1e40af;--robust:#0f7a3d;--sugg:#4f9e69;--frag:#c9772f;--unrel:#b23a3a;--unrep:#9b8ec4}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);
font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"PingFang SC",sans-serif}
.wrap{display:grid;grid-template-columns:232px 1fr;min-height:100vh}
aside{background:linear-gradient(180deg,#1e3a8a,#1e293b);color:#e6ecf7;padding:16px}
aside .brand{font-weight:700;letter-spacing:.02em}
aside .tag{font-size:11px;color:#a9b7cf;margin-bottom:14px}
aside .case{padding:8px 10px;border-radius:8px;background:#ffffff14;margin-bottom:6px;color:#dbe4f2}
aside .case.on{background:#fff;color:#1e3a8a;font-weight:600}
main{padding:20px 26px;max-width:1120px}
h1{font-size:18px;margin:0 0 2px}
.sub{color:var(--dim);font-size:12px;margin-bottom:16px}
.pill{display:inline-block;font-size:11px;padding:1px 8px;border-radius:999px;background:#dbe6ff;color:var(--ini2)}
.tabs{display:flex;gap:6px;margin:2px 0 12px}
.tab{font-size:12px;padding:5px 12px;border-radius:8px;border:1px solid var(--line);background:#fff;color:var(--dim)}
.tab.on{border-color:var(--ini);color:#fff;background:var(--ini)}
.chatbar{display:flex;gap:8px;margin:0 0 16px}
.chatbar input{flex:1;padding:9px 12px;border:1px solid var(--line);border-radius:10px;background:#fff;font-size:13px;color:var(--fg)}
.chatbar button{padding:9px 16px;border:none;border-radius:10px;background:var(--ini);color:#fff;font-size:13px}
.kpis{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:8px 0 18px}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px 12px}
.kpi .n{font-size:22px;font-weight:700}.kpi .l{font-size:11px;color:var(--dim)}
section{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:14px 16px;margin-bottom:16px}
section h2{font-size:14px;margin:0 0 10px;display:flex;justify-content:space-between;align-items:center}
section h2 .hint{font-size:11px;color:var(--dim);font-weight:400}
.mods{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px}
.mod{font-size:12px;padding:3px 10px;border-radius:999px;border:1px solid var(--line);background:#f5f7fb;color:var(--dim)}
.mod.on{background:var(--ini);border-color:var(--ini);color:#fff}
.row{display:flex;gap:14px;align-items:center;font-size:12px;color:var(--dim)}
.btn{padding:6px 14px;border:none;border-radius:8px;background:var(--ini);color:#fff;font-size:12px}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{border-bottom:1px solid var(--line);padding:7px 9px;text-align:left;white-space:nowrap}
th{color:var(--dim);font-weight:500}
.cls{padding:1px 8px;border-radius:999px;font-size:12px;color:#fff}
.robust{background:var(--robust)}.sensitive{background:#2f6fd0}.unreplicated{background:var(--unrep)}
.suggestive{background:var(--sugg)}
.fragile{background:var(--frag)}.unreliable{background:var(--unrel)}
.act{font-size:12px;padding:1px 7px;border-radius:6px;border:1px solid var(--line)}
.include{border-color:var(--robust);color:var(--robust)}
.flag_conflict{border-color:var(--frag);color:var(--frag)}
.downgrade{border-color:var(--unrel);color:var(--unrel)}
.bar{height:7px;background:#e7ebf2;border-radius:4px;width:84px;display:inline-block;vertical-align:middle}
.bar>i{display:block;height:100%;border-radius:4px;background:var(--ini)}
.lanes{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}
.lane{border:1px solid var(--line);border-radius:10px;padding:10px}
.lane h3{font-size:12px;margin:0 0 8px;color:var(--dim)}
.chip{display:inline-block;font-size:12px;padding:2px 8px;margin:2px 3px 2px 0;border-radius:999px;background:#eef2f9}
.gaps{font-size:13px;color:var(--dim)}
.gaps code{background:#eef2f9;padding:1px 6px;border-radius:6px}
.small{font-size:11px;color:var(--dim)}
"""


def _mods():
    on = "".join(f'<span class="mod on">{m}</span>' for m in MODULES_ON)
    off = "".join(f'<span class="mod">{m}</span>' for m in MODULES_OFF)
    return on + off


def _lane_badges(df):
    out = []
    for lane in LANES:
        genes = [html.escape(str(g)) for g in df[df["reliability_class"] == lane]["id"].tolist()]
        chips = "".join(f'<span class="chip">{g}</span>' for g in genes) or '<span class="small">—</span>'
        out.append(f'<div class="lane"><h3>{LANE_ZH[lane]} · {lane} ({len(genes)})</h3>{chips}</div>')
    return "".join(out)


def _table(df):
    rows = []
    for _, r in df.iterrows():
        score = float(r.get("jev_judgment", 0) or 0)
        act = str(r.get("judge_action", ""))
        cls = str(r.get("reliability_class", ""))
        rows.append(
            "<tr>"
            f"<td><b>{html.escape(str(r.get('id','')))}</b></td>"
            f"<td>{r.get('n_cohorts','')}</td>"
            f"<td>{r.get('meta_z','')}</td>"
            f"<td>{html.escape(str(r.get('resolution','')))}</td>"
            f'<td><span class="cls {cls}">{html.escape(cls)}</span></td>'
            f'<td><span class="bar"><i style="width:{min(100,int(score*100))}%"></i></span> {score:.2f}</td>'
            f'<td><span class="act {html.escape(act)}">{html.escape(act)}</span></td>'
            "</tr>")
    return "\n".join(rows)


HOME_CSS = """
:root{--bg:#e7ecf5;--card:#fff;--line:#d8dfea;--fg:#16202e;--dim:#66717f;--ini:#2563eb;--ini2:#1e40af}
*{box-sizing:border-box}
body{margin:0;background:radial-gradient(1200px 600px at 50% -10%,#dbe6ff,#e7ecf5);color:var(--fg);
font:14px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"PingFang SC",sans-serif;min-height:100vh}
.top{display:flex;align-items:center;justify-content:space-between;padding:16px 26px}
.top .brand{font-weight:700}.top .tag{font-size:12px;color:var(--dim);margin-left:8px}
.top .me{font-size:12px;color:var(--dim)}
.hero{max-width:820px;margin:6vh auto 0;padding:0 20px;text-align:center}
.hero h1{font-size:30px;margin:0 0 8px}
.hero p{color:var(--dim);margin:0 0 22px}
.askbox{background:#fff;border:1px solid var(--line);border-radius:16px;box-shadow:0 10px 30px #1e3a8a14;padding:14px}
.askbox textarea{width:100%;border:none;outline:none;resize:none;font:15px/1.6 inherit;color:var(--fg);height:64px}
.askfoot{display:flex;align-items:center;justify-content:space-between;margin-top:8px}
.upload{font-size:12px;color:var(--dim)}
.go{background:var(--ini);color:#fff;border:none;border-radius:10px;padding:9px 18px;font-size:14px}
.chips{display:flex;flex-wrap:wrap;gap:6px;justify-content:center;margin:14px 0}
.chip{font-size:12px;padding:3px 10px;border-radius:999px;border:1px solid var(--line);background:#fff;color:var(--dim)}
.chip.on{background:var(--ini);border-color:var(--ini);color:#fff}
.modes{display:grid;grid-template-columns:1fr 1fr;gap:14px;max-width:820px;margin:26px auto;padding:0 20px}
.mode{background:#fff;border:1px solid var(--line);border-radius:14px;padding:16px}
.mode h3{margin:0 0 6px;font-size:15px}.mode p{margin:0;color:var(--dim);font-size:12px}
.recent{max-width:820px;margin:0 auto;padding:0 20px 60px}
.recent h4{font-size:12px;color:var(--dim);text-transform:uppercase;letter-spacing:.06em;margin:20px 0 8px}
.recent .item{background:#fff;border:1px solid var(--line);border-radius:10px;padding:10px 12px;margin-bottom:8px;font-size:13px}
.recent .item span{color:var(--dim);font-size:12px;float:right}
"""


def _home(out=None):
    chips_on = "".join(f'<span class="chip on">{m}</span>' for m in MODULES_ON)
    chips_off = "".join(f'<span class="chip">{m}</span>' for m in MODULES_OFF)
    doc = f"""<!doctype html><html lang="zh"><head><meta charset="utf-8">
<title>VeriOmics · 多组学报告系统</title><style>{HOME_CSS}</style></head><body>
  <div class="top">
    <div><span class="brand">VeriOmics</span><span class="tag">多组学报告系统</span></div>
    <div class="me">L1 数据 · L2 分析 · L3 报告</div>
  </div>
  <div class="hero">
    <h1>上传数据，出具可核验的多组学报告</h1>
    <p>面向生殖与妇科肿瘤：自动筛选目标基因、整合证据、标注冲突并给出可靠性分级。</p>
    <div class="askbox">
      <textarea>给该病人出多组学报告：纳入脂代谢/非靶代谢相关基因，标注冲突与可靠性</textarea>
      <div class="askfoot">
        <span class="upload">＋ 上传：测序 / 质谱 / 临床数据</span>
        <button class="go">运行</button>
      </div>
    </div>
    <div class="chips">{chips_on}{chips_off}</div>
  </div>
  <div class="modes">
    <div class="mode"><h3>单病人报告</h3><p>输入一个病例的多组学数据 → 输出该病人的可核验报告。</p></div>
    <div class="mode"><h3>跨队列科研筛选</h3><p>选择队列与机制 → 跨队列证据整合、可靠性分级与冲突标注。</p></div>
  </div>
  <div class="recent">
    <h4>最近任务</h4>
    <div class="item">病例 001 · 卵巢储备下降 <span>exploratory</span></div>
    <div class="item">DOR 跨队列 · 脂代谢 / 非靶代谢 <span>0 robust</span></div>
    <div class="item">妇瘤（卵巢癌）· 缺氧 / 凋亡（拟） <span>—</span></div>
  </div>
</body></html>"""
    out = os.path.expanduser(out or os.path.join(ROOT, "results", "home.html"))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w", encoding="utf-8").write(doc)
    return {"mode": "report_html", "view": "home", "out": out}


def run(table=None, out=None, case="病例 001 · 卵巢储备下降", view="workspace"):
    if view == "home":
        return _home(out)
    df = pd.read_csv(os.path.expanduser(table))
    backend = str(df["judge_backend"].iloc[0]) if "judge_backend" in df and len(df) else "?"
    cnt = Counter(df.get("reliability_class", pd.Series(dtype=str)).tolist())
    n_conflict = int((df.get("judge_action", pd.Series(dtype=str)) == "flag_conflict").sum())
    n_robust = cnt.get("robust", 0)

    doc = f"""<!doctype html><html lang="zh"><head><meta charset="utf-8">
<title>VeriOmics · 多组学报告</title><style>{CSS}</style></head><body>
<div class="wrap">
  <aside>
    <div class="brand">VeriOmics</div>
    <div class="tag">多组学报告系统</div>
    <div class="case on">{html.escape(case)}</div>
    <div class="case">+ 新建任务</div>
    <div class="case small" style="background:transparent;color:#9fb0cf">历史：DOR · 妇瘤（扩）</div>
  </aside>
  <main>
    <h1>{html.escape(case)}</h1>
    <div class="sub">层级 L1 数据 → L2 分析 → L3 报告/应用 ·
      <span class="pill">exploratory</span> · 判定后端 {html.escape(backend)}</div>

    <div class="tabs">
      <div class="tab on">结果</div><div class="tab">对话</div>
      <div class="tab">计算</div><div class="tab">轨迹</div>
    </div>
    <div class="chatbar">
      <input value="给该病人出多组学报告：纳入脂代谢/非靶代谢相关基因，标注冲突与可靠性" readonly>
      <button>发送</button>
    </div>

    <section>
      <h2>筛选目标基因 <span class="hint">L2 分析 · 选择要筛的模块</span></h2>
      <div class="mods">{_mods()}</div>
      <div class="row">数据：mouse 15 · human 5 ｜ 机制：全部 ｜ 最小队列数 3
        <button class="btn">运行筛选</button></div>
    </section>

    <div class="kpis">
      <div class="kpi"><div class="n">{len(df)}</div><div class="l">候选证据</div></div>
      <div class="kpi"><div class="n" style="color:var(--robust)">{n_robust}</div><div class="l">可靠 (robust)</div></div>
      <div class="kpi"><div class="n" style="color:var(--frag)">{n_conflict}</div><div class="l">冲突/待核</div></div>
      <div class="kpi"><div class="n">{3}</div><div class="l">证据缺口</div></div>
    </div>

    <section>
      <h2>候选证据表 <span class="hint">每行含方向·冲突·可靠性·Jev 判断</span></h2>
      <table><thead><tr>
        <th>gene / 靶点</th><th>队列数</th><th>meta_z</th><th>冲突</th>
        <th>可靠性</th><th>Jev 判断</th><th>动作</th>
      </tr></thead><tbody>
      {_table(df)}
      </tbody></table>
    </section>

    <section>
      <h2>可靠性分层 <span class="hint">分级而非断言</span></h2>
      <div class="lanes">{_lane_badges(df)}</div>
    </section>

    <section>
      <h2>证据缺口 <span class="hint">下一步取证（voI）</span></h2>
      <div class="gaps">
        <code>独立人类队列</code> <code>eQTL 共定位</code> <code>单细胞定位</code>
        —— 补齐后重估相关候选的可靠性等级。
      </div>
    </section>

    <div class="small">全部输出为 exploratory，未经验证不得用于临床。判断链：证据 → 校准 p → 冲突分类 → Jev 判断 → 报告。</div>
  </main>
</div></body></html>"""
    out = os.path.expanduser(out or os.path.join(ROOT, "results", "workspace.html"))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w", encoding="utf-8").write(doc)
    return {"mode": "report_html", "rows": len(df), "backend": backend, "out": out}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table")
    ap.add_argument("--out")
    ap.add_argument("--view", default="workspace", choices=["workspace", "home"])
    a = ap.parse_args()
    print(json.dumps(run(a.table, a.out, view=a.view), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
