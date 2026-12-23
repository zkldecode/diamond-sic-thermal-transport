#!/usr/bin/env python3
"""Summarize block-averaged interface diagnostics; Python standard library only."""
import argparse
import csv
import math
import statistics
from pathlib import Path

STAGES = ("npt", "nvt", "nve", "relax", "production", "pdos")


def read_table(path):
    header = None
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("# Step "):
            header = line.lstrip("# ").split()
        elif line.strip() and not line.startswith("#"):
            values = [float(v) for v in line.split()]
            if header is None or len(values) != len(header):
                raise ValueError(f"Unexpected columns in {path.name}")
            if not all(math.isfinite(v) for v in values):
                raise ValueError(f"Non-finite data in {path.name}")
            rows.append(dict(zip(header, values)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path("."))
    parser.add_argument("--tail-fraction", type=float, default=0.5,
                        help="Fraction of final blocks to summarize (default 0.5).")
    args = parser.parse_args()
    if not 0 < args.tail_fraction <= 1:
        parser.error("--tail-fraction must be in (0, 1]")
    summaries, report = [], [
        "界面应力检查（λ=1，z 自由）",
        "Pnormal 是界面法向合力/面积：正值为压缩，负值为拉伸。",
        "它不是局部原子 virial 应力；均值不能替代界面局部应力分布。",
        "以下使用各阶段最后 {:.0%} 的已输出时间块。std 是块间波动，不是均值误差。".format(args.tail_fraction),
        "需结合完整时间序列判断是否松弛；短时间均值接近零不证明完全无应力。", ""]
    for stage in STAGES:
        path = args.directory / ("interface_" + stage + ".dat")
        if not path.exists():
            report.append(f"{stage}: 尚无输出。")
            continue
        rows = read_table(path)
        if not rows:
            report.append(f"{stage}: 尚无完整时间块。")
            continue
        tail = rows[-max(1, math.ceil(len(rows)*args.tail_fraction)):]
        item = {"stage": stage, "total_blocks": len(rows), "tail_blocks": len(tail)}
        for key in ("Pnormal_GPa", "Txz_GPa", "Tyz_GPa", "PlaneGap_A", "EndSpan_A",
                    "Tmobile_K", "TEndZ_K", "Area_A2", "Ucross_eV", "VCOMz_A_ps"):
            vals = [row[key] for row in tail]
            item[key+"_mean"] = statistics.mean(vals)
            item[key+"_block_std"] = statistics.stdev(vals) if len(vals)>1 else float("nan")
        for key in ("PlaneGap_A", "EndSpan_A"):
            item[key+"_first_block"] = rows[0][key]
            item[key+"_last_block"] = rows[-1][key]
        item["max_abs_block_force_residual_eV_A"] = max(abs(r["ForceResidual_eV_A"]) for r in rows)
        item["max_block_mobile_outside_profile"] = max(r["MobileOutsideProfile"] for r in rows)
        summaries.append(item)
        report.append("{}: {} 块，尾段 {} 块；Pnormal={:.6g} GPa，块间std={:.4g} GPa；平均面间距={:.6g} Å；端部平均面间距={:.6g} Å。".format(
            stage, len(rows), len(tail), item["Pnormal_GPa_mean"], item["Pnormal_GPa_block_std"],
            item["PlaneGap_A_mean"], item["EndSpan_A_mean"]))
        if item["max_block_mobile_outside_profile"] > 0:
            report.append("  注意：有 mobile 原子移出原始温度分箱范围。检查漂移/膨胀，调整分箱后再计算热阻。")
    if not summaries:
        raise SystemExit("No completed stress blocks. Run LAMMPS or wait for the first output interval.")
    with (args.directory/"stress_summary.csv").open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    report += ["", "与固定 z 的对照应使用相同势函数、温度和统计时长，比较平衡后的均值、波动及面间距/样品长度。",
               "释放 z 不能消除所有应力：本模型仍有 x/y 周期匹配与端部 x/y 约束。",
               "固定原子面成员的平均间距不是所有跨界面键长；EndSpan 是两端原子组平均 z 的差。"]
    text = "\n".join(report)+"\n"
    (args.directory/"stress_summary.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
