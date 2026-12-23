"""Benchmark report: figures and tables comparing optimisation stages. Usage: see benchmarks/README.md.

Needs stylia (Ersilia's plotting package); uses only the standard library otherwise.
"""

import argparse
import csv
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bench import CASES  # noqa: E402  (bench.py has no third-party imports at module level)

CASE_ORDER = [c.name for c in CASES]
KINDS = ["narrow", "wide"]
COST_CASES = ["read_cloud_1k", "read_cloud_1k_warm", "read_cloud_10k", "pull_full", "push"]  # cases that talk to the remote store


def num(r, col):
  v = r.get(col)
  try:
    return float(v) if v not in (None, "") else None
  except ValueError:
    return None


def stage_from_filename(path):
  parts = Path(path).stem.split("_")
  return "_".join(parts[2:]) if len(parts) > 2 else None


def load(files):
  rows = []
  for f in files:
    with open(f, newline="") as fh:
      for r in csv.DictReader(fh):
        r["stage"] = r.get("label") or stage_from_filename(f) or r.get("isaura_version", "?")
        rows.append(r)
  return rows


def metrics(r, prices):
  """Derived numbers for one run; cost only for cases that talk to the remote store."""
  def s(*cols):
    vals = [num(r, c) for c in cols]
    return sum(v for v in vals if v is not None) if any(v is not None for v in vals) else None

  peak = num(r, "peak_rss_mb")
  m = {
    "wall_s": num(r, "wall_s"),
    "peak_gb": peak / 1024 if peak is not None else None,
    "down_mb": s("local_down_mb", "cloud_down_mb", "net_rx_mb"),
    "requests": s("local_requests", "cloud_requests"),
    "cost_usd": None,
  }
  if r["case"] in COST_CASES:
    gets, puts, mb = s("cloud_get", "cloud_head") or 0, s("cloud_put", "cloud_list") or 0, num(r, "cloud_down_mb") or 0
    m["cost_usd"] = gets / 1000 * prices["get_per_1000"] + puts / 1000 * prices["put_list_per_1000"] + mb / 1000 * prices["egress_per_gb"]
  return m


def aggregate(rows, prices):
  """{(kind, case, stage): {"n", "fail", metric: (median, min, max, values)}}"""
  groups = defaultdict(list)
  for r in rows:
    groups[(r["kind"], r["case"], r["stage"])].append(r)
  out = {}
  for key, rs in groups.items():
    ok = [metrics(r, prices) for r in rs if r["status"] == "ok"]
    agg = {"n": len(ok), "fail": sorted({r["status"] for r in rs if r["status"] != "ok"})}
    for k in ("wall_s", "peak_gb", "down_mb", "requests", "cost_usd"):
      vals = [m[k] for m in ok if m[k] is not None]
      agg[k] = (statistics.median(vals), min(vals), max(vals), vals) if vals else None
    out[key] = agg
  return out


def stage_order(rows, wanted):
  if wanted:
    return wanted
  first = {}
  for i, r in enumerate(rows):
    first.setdefault(r["stage"], (r.get("date", ""), i))
  return sorted(first, key=first.get)


def present_cases(agg):
  have = {case for (_, case, _) in agg}
  return [c for c in CASE_ORDER if c in have] + sorted(have - set(CASE_ORDER))


# ---------- figures ----------

FAMILIES = [
  ("Writes", ["write_full", "write_20x1k"]),
  ("Local reads", ["read_1k", "read_1k_warm", "read_10k", "read_100k", "read_full", "read_full_csv"]),
  ("Cloud reads, push and pull", ["read_cloud_1k", "read_cloud_1k_warm", "read_cloud_10k", "push", "pull_full", "pull_remote_full"]),
]
KIND_COLOR = {"narrow": "plum", "wide": "blue"}
GRID_HEIGHT = 0.6  # 3-row grids are unreadable at stylia's default height for slides


def plain_ticks(ax, suffix="", prefix="", log=False):
  from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

  if log:
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    ax.yaxis.set_minor_formatter(NullFormatter())

  def f(v, _):
    # 3 significant digits below 10, so close ticks (1.02, 1.04) stay distinct
    return f"{prefix}{v:,.0f}{suffix}" if v >= 10 or v == int(v) else f"{prefix}{v:.3g}{suffix}"

  ax.yaxis.set_major_formatter(FuncFormatter(f))


def stage_axis(ax, stages):
  ax.set_xticks(range(len(stages)))
  ax.set_xticklabels(stages, rotation=30, ha="right")
  ax.set_xlim(-0.5, len(stages) - 0.5)


def draw_metric(ax, stylia, agg, kind, case, stages, metric, style):
  """One panel: a case across stages; repeats (or min-max) light, median in full colour."""
  nc = stylia.NamedColors()
  color = KIND_COLOR[kind]
  xs, meds = [], []
  for i, st in enumerate(stages):
    a = agg.get((kind, case, st))
    if not a or not a[metric]:
      continue
    med, lo, hi, vals = a[metric]
    xs.append(i)
    meds.append(med)
    if style == "range":
      ax.vlines(i, lo, hi, color=nc.get(color, lighten=0.4))
    else:
      ax.scatter([i] * len(vals), vals, color=nc.get(color, lighten=0.5))
  if xs:
    ax.plot(xs, meds, marker="o", color=getattr(nc, color))
  else:
    fails = sorted({f for st in stages if (a := agg.get((kind, case, st))) for f in a["fail"]})
    ax.text(0.5, 0.5, "failed: " + ", ".join(fails) if fails else "no data", transform=ax.transAxes, ha="center", va="center")
  stage_axis(ax, stages)
  ax.set_ylim(bottom=0)


def figure_grid(stylia, agg, stages, cases, kind, metric, ylabel, path, style):
  cases = [c for c in cases if any(agg.get((kind, c, st)) for st in stages)]
  ncols = 4
  nrows = max(1, math.ceil(len(cases) / ncols))
  fig, axs = stylia.create_figure(nrows, ncols, height=GRID_HEIGHT if nrows > 1 else None)
  for i in range(nrows * ncols):
    ax = axs.next()
    if i >= len(cases):
      ax.axis("off")
      continue
    draw_metric(ax, stylia, agg, kind, cases[i], stages, metric, style)
    plain_ticks(ax)
    stylia.label(ax, xlabel="", ylabel=ylabel if i % ncols == 0 else "", title=cases[i])
  stylia.save_figure(str(path))


def figure_speedup(stylia, agg, stages, path):
  """Reference median time / stage median time: every case on one scale, one panel per family."""
  base = stages[0]
  pal = stylia.CategoricalPalette("ersilia").get(max(len(c) for _, c in FAMILIES))
  fig, axs = stylia.create_figure(len(KINDS), len(FAMILIES), height=GRID_HEIGHT)
  for r, kind in enumerate(KINDS):
    for c, (family, cases) in enumerate(FAMILIES):
      ax = axs.next()
      ax.axhline(1, color="0.7")
      for case, color in zip(cases, pal):
        b = agg.get((kind, case, base))
        if not b or not b["wall_s"]:
          continue
        pts = [(i, b["wall_s"][0] / a["wall_s"][0]) for i, st in enumerate(stages) if (a := agg.get((kind, case, st))) and a["wall_s"]]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", color=color, label=case)
      stage_axis(ax, stages)
      plain_ticks(ax, suffix="×", log=True)
      stylia.label(ax, xlabel="", ylabel=f"{kind}: speed-up vs {base}" if c == 0 else "", title=family if r == 0 else "")
      if ax.get_legend_handles_labels()[0]:
        ax.legend(loc="best")  # fewest lines covered
  stylia.save_figure(str(path))


def figure_cost(stylia, agg, stages, path):
  pal = stylia.CategoricalPalette("ersilia").get(len(COST_CASES))
  fig, axs = stylia.create_figure(1, 2)
  for kind in KINDS:
    ax = axs.next()
    for case, color in zip(COST_CASES, pal):
      pts = [(i, a["cost_usd"][0]) for i, st in enumerate(stages) if (a := agg.get((kind, case, st))) and a["cost_usd"]]
      if pts:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", color=color, label=case)
    stage_axis(ax, stages)
    plain_ticks(ax, prefix="$", log=True)
    stylia.label(ax, xlabel="", ylabel="Estimated AWS cost per operation" if kind == KINDS[0] else "", title=f"{kind} model")
    if ax.get_legend_handles_labels()[0]:
      ax.legend(loc="center")  # costs sit at the top and bottom; the middle is empty
  stylia.save_figure(str(path))


# ---------- tables ----------

def fmt(metric, v):
  if v is None:
    return ""
  if metric == "cost_usd":
    return f"${v:.4f}" if v < 1 else f"${v:,.2f}"
  if metric == "requests":
    return f"{v:,.0f}"
  if metric == "peak_gb":
    return f"{v:.2f}"
  return f"{v:,.1f}" if v < 1000 else f"{v:,.0f}"


def table(agg, stages, cases, kind, metric, lower_is_better=True):
  head = "| case | " + " | ".join(stages) + " |\n|---|" + "---|" * len(stages)
  lines = [head]
  for case in cases:
    base = agg.get((kind, case, stages[0]))
    cells = []
    for st in stages:
      a = agg.get((kind, case, st))
      if not a:
        cells.append("")
      elif not a[metric]:
        cells.append(", ".join(a["fail"]) if a["fail"] else "")
      else:
        cell = fmt(metric, a[metric][0])
        if st != stages[0] and base and base[metric] and a[metric][0] and lower_is_better:
          ratio = base[metric][0] / a[metric][0]
          cell += f" ({ratio:.1f}× better)" if ratio >= 1.05 else (f" ({1 / ratio:.1f}× worse)" if ratio <= 0.95 else " (=)")
        cells.append(cell)
    if any(cells):
      lines.append(f"| {case} | " + " | ".join(cells) + " |")
  return "\n".join(lines)


def write_markdown(path, agg, rows, stages, cases, prices, figs):
  info = {}
  for r in rows:
    info.setdefault(r["stage"], (r.get("date", ""), r.get("isaura_version", ""), r.get("git_commit", ""), r.get("harness_version", "")))
  out = ["# isaura benchmark report", "", "Generated by `benchmarks/report.py`. Values are medians over repeats; costly cases ran once.", "", "## Stages", "",
         "| stage | date | isaura | commit | harness |", "|---|---|---|---|---|"]
  out += [f"| {st} | {d} | {v} | {c} | {h or '?'} |" for st, (d, v, c, h) in ((s, info[s]) for s in stages)]
  if len({info[s][3] for s in stages}) > 1:
    out += ["", "**Warning:** stages were measured with different harness versions; compare them with care."]
  out += ["", "## Figures", ""] + [f"![{name}]({p.name})" for name, p in figs] + [""]
  sections = [("Wall time (s)", "wall_s"), ("Peak memory (GB)", "peak_gb"), ("Data downloaded (MB)", "down_mb"),
              ("S3 requests", "requests"), ("Estimated AWS cost per operation (USD)", "cost_usd")]
  for title, metric in sections:
    out += [f"## {title}", ""]
    if metric == "cost_usd":
      out += [f"Prices from `aws_prices.json` (checked {prices['checked']}, {prices['region']}): GET/HEAD ${prices['get_per_1000']} per 1,000, "
              f"PUT/LIST ${prices['put_list_per_1000']} per 1,000, egress ${prices['egress_per_gb']}/GB. "
              "Only cases that talk to the remote store; egress is free if the reader runs in the same AWS region.", ""]
    for kind in KINDS:
      kc = COST_CASES if metric == "cost_usd" else cases
      out += [f"**{kind}**", "", table(agg, stages, kc, kind, metric), ""]
  path.write_text("\n".join(out) + "\n")


def main():
  ap = argparse.ArgumentParser(description="isaura benchmark report")
  ap.add_argument("files", nargs="*", help="results CSVs (default: all in benchmarks/results)")
  ap.add_argument("--stages", nargs="+", help="stages to include, in order (default: all, by date; the first is the reference)")
  ap.add_argument("--out", default=str(HERE / "report"), help="output directory (default: benchmarks/report)")
  args = ap.parse_args()
  files = args.files or sorted((HERE / "results").glob("*.csv"))
  if not files:
    sys.exit("no results found")
  rows = load(files)
  prices = json.loads((HERE / "aws_prices.json").read_text())
  stages = stage_order(rows, args.stages)
  rows = [r for r in rows if r["stage"] in stages]
  agg = aggregate(rows, prices)
  cases = present_cases(agg)
  out = Path(args.out)
  out.mkdir(parents=True, exist_ok=True)

  import stylia

  # Format: slide | Style: ersilia — change with stylia.set_format() / stylia.set_style()
  stylia.set_format("slide")
  stylia.set_style("ersilia")
  figs = [("Speed-up vs reference stage", out / "speedup.png")]
  figure_speedup(stylia, agg, stages, figs[0][1])
  grids = [("wall_s", "Wall time (s)", "wall_time", "points"), ("peak_gb", "Peak memory (GB)", "peak_memory", "range"),
           ("down_mb", "Downloaded (MB)", "downloaded", "range"), ("requests", "S3 requests", "requests", "range")]
  for metric, ylabel, name, style in grids:
    for kind in KINDS:
      path = out / f"{name}_{kind}.png"
      figure_grid(stylia, agg, stages, cases, kind, metric, ylabel, path, style)
      figs.append((f"{ylabel}, {kind} model", path))
  figs.append(("Estimated AWS cost per operation", out / "aws_cost.png"))
  figure_cost(stylia, agg, stages, figs[-1][1])
  write_markdown(out / "report.md", agg, rows, stages, cases, prices, figs)
  print(f"report -> {out / 'report.md'} ({len(stages)} stages: {', '.join(stages)})")


if __name__ == "__main__":
  main()
