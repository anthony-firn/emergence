#!/usr/bin/env python3
"""Check Emergence's mini8 flow against open-source EDA tools.

    python3 run.py [export|equiv|synth|sim|sta|load|all]      (default: all)

Needs on PATH: cargo, yosys, iverilog and vvp; for `sta`, OpenSTA as `sta` or
inside `openroad`. IHP SG13G2 cell views are fetched by fetch_ihp.sh into a
cache outside the repository. Generated files go to build/ (not committed);
the numbers go to results/. See analysis/external-checks.md.
"""
import csv
import os
import random
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FLUID = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
RTL = os.path.normpath(os.path.join(HERE, "..", "mini8.v"))
B = os.path.join(HERE, "build")
R = os.path.join(HERE, "results")
GATE = os.path.join(B, "mini8_emergence.v")
CELLS = os.path.join(B, "emergence_cells.v")
ELIB = os.path.join(B, "emergence_1v20_300k.lib")
NLIB = os.path.join(B, "emergence_1v20_300k_narrow.lib")
ADD8 = os.path.join(HERE, "add8.v")
# The loadable variant of mini8 from the author's tt-mini8 project, which
# needs fan-out repair (chip::buffer).
LOAD = os.path.join(HERE, "mini8_load.v")
# Port values after each edge: reset, then Fibonacci mod 256 every 9 cycles.
FIB = [0, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 121]


def run(cmd, **kw):
    p = subprocess.run(cmd, text=True, capture_output=True, **kw)
    if p.returncode:
        sys.exit(f"{' '.join(cmd[:3])}... failed:\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}")
    return p.stdout


def yosys(script, log):
    with open(log, "w") as f:
        f.write(script)
    p = subprocess.run(["yosys", "-q", "-l", log + ".out", "-s", log], text=True, capture_output=True)
    return p.returncode, open(log + ".out").read()


def ihp():
    return run(["sh", os.path.join(HERE, "fetch_ihp.sh")]).strip()


def write_csv(name, rows):
    with open(os.path.join(R, name), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    print(f"--- results/{name}")
    for r in rows:
        print("   ", ", ".join(map(str, r)))


def export():
    """mini8 on the flow's own library (characterised once per machine, then
    cached) and on the flow's earlier 1-12 fF grid, and the add8 control
    design."""
    for design, extra in [(RTL, []), (RTL, ["narrow"]), (ADD8, [])]:
        run(["cargo", "run", "-q", "--release", "-p", "chip", "--example", "export_eda", "--", design, B, *extra], cwd=FLUID)
    for f in ["mini8_emergence_sta.txt", "mini8_emergence_sta_narrow.txt", "add8_emergence_sta.txt"]:
        shutil.copy(os.path.join(B, f), os.path.join(R, f))


# Gold: Yosys's own reading of the RTL. Gate: Emergence's netlist on the cell
# models. Registers carry the same names on both sides; equiv_induct proves
# by one-step induction that if every pair agrees in one cycle it agrees in
# the next, from any state, not only from reset.
EQUIV = """read_verilog {rtl}
prep -top {top}
async2sync
dffunmap
rename {top} gold
design -stash gold
read_verilog {cells} {gate}
prep -top {top}
flatten
async2sync
dffunmap
rename {top} gate
design -stash gate
design -copy-from gold -as gold gold
design -copy-from gate -as gate gate
equiv_make gold gate equiv
hierarchy -top equiv
equiv_induct -seq 1
equiv_status {strict}
"""


def prove(gate, tag, strict=False, rtl=RTL, top="mini8"):
    """(points, proven, unproven); with `strict`, Yosys itself fails unless all are proven."""
    code, out = yosys(EQUIV.format(rtl=rtl, top=top, cells=CELLS, gate=gate, strict="-assert" if strict else ""),
                      os.path.join(B, f"equiv_{tag}.ys"))
    m = re.search(r"Found (\d+) \$equiv cells.*?Of those cells (\d+) are proven and (\d+) are unproven", out, re.S)
    if code or not m:
        sys.exit(f"equivalence NOT proven or did not run ({tag}):\n{out[-2000:]}")
    return tuple(map(int, m.groups()))


def equiv(mutants=20):
    found, proven, unproven = prove(GATE, "emergence", strict=True)
    rows = [["netlist", "equiv_points", "proven", "unproven", "result"],
            ["emergence", found, proven, unproven, "proven equivalent"]]
    # Teeth: change one 2-input gate's kind; the proof must fail.
    text = open(GATE).read().splitlines()
    sites = [i for i, l in enumerate(text) if re.match(r"\s+EMG_(NAND2|NOR2|XOR2) ", l)]
    swap = {"NAND2": "NOR2", "NOR2": "NAND2", "XOR2": "NAND2"}
    caught = 0
    for i in random.Random(1).sample(sites, mutants):
        mut = list(text)
        kind = re.match(r"\s+EMG_(\w+)", mut[i]).group(1)
        mut[i] = mut[i].replace(f"EMG_{kind} ", f"EMG_{swap[kind]} ", 1)
        path = os.path.join(B, "mutant.v")
        open(path, "w").write("\n".join(mut) + "\n")
        caught += prove(path, "mutant")[2] > 0
    rows.append([f"{mutants} single-gate mutants", "", "", "", f"{caught} of {mutants} caught"])
    write_csv("equivalence.csv", rows)


def sim(name, files, defines=()):
    """Trace of one netlist, or None if an output is unknown (x) after reset."""
    vvp = os.path.join(B, f"{name}.vvp")
    trace = os.path.join(B, f"trace_{name}.csv")
    run(["iverilog", "-g2005", "-s", "tb", "-o", vvp, f'-DTRACE="{trace}"', *(f"-D{d}" for d in defines),
         os.path.join(HERE, "tb_mini8.v"), *files])
    p = subprocess.run(["vvp", "-n", vvp], text=True, capture_output=True)
    return None if p.returncode or "FAIL" in p.stdout else open(trace).read()


def synth_script(lib, out, ties="", abc_lib=None):
    return f"""read_verilog {RTL}
synth -top mini8 -flatten
dfflegalize -cell $_DFF_P_ 01
dfflibmap -liberty {lib}
abc -liberty {abc_lib or lib}
{ties}
opt_clean -purge
stat -liberty {lib}
write_verilog -noattr -noexpr {out}
"""


def abc_lib():
    """ABC crashes (SIGSEGV) on a library without a usable buffer, and
    Emergence has none: give ABC a copy with a buffer priced as two inverters
    (4 transistors). synthesis.csv shows whether ABC used it."""
    s = open(ELIB).read()
    a, b = s.index("  cell (EMG_INV)"), s.index("  cell (EMG_NAND2)")
    buf = s[a:b].replace("EMG_INV", "EMG_BUF").replace('"!A"', '"A"').replace("negative_unate", "positive_unate")
    buf = buf.replace("    area : 2;", "    area : 4;", 1)
    path = os.path.join(B, "emergence_abc.lib")
    open(path, "w").write(s[:a] + buf + s[a:])
    return path


def synth():
    d = ihp()
    ilib = os.path.join(d, "sg13g2_stdcell_typ_1p20V_25C.lib")
    # Transistors per IHP cell, from its CDL netlist (devices times m).
    per = {}
    cell = None
    for line in open(os.path.join(d, "sg13g2_stdcell.cdl")):
        if line.upper().startswith(".SUBCKT"):
            cell = line.split()[1]
            per[cell] = 0
        elif cell and line[:1] in "Mm":
            m = re.search(r"\bm=(\d+)", line)
            per[cell] += int(m.group(1)) if m else 1
    emg = {"EMG_INV": 2, "EMG_NAND2": 4, "EMG_NOR2": 4, "EMG_XOR2": 16, "EMG_FA": 44, "EMG_DFF": 18, "EMG_BUF": 4}
    jobs = [("yosys_abc_emergence_cells", ELIB, "", emg, dict(abc_lib=abc_lib())),
            ("yosys_abc_ihp_sg13g2", ilib, "hilomap -singleton -hicell sg13g2_tiehi L_HI -locell sg13g2_tielo L_LO", per, {})]
    rows = [["netlist", "cells", "flip_flops", "transistors", "lib_area", "cell_mix"]]
    st = open(os.path.join(R, "mini8_emergence_sta.txt")).read()
    mix = dict((k, int(v)) for k, v in re.findall(r'"(\w+)": (\d+)', st))
    rows.append(["emergence (chip::synth)", sum(mix.values()), mix.get("DFF", 0),
                 re.search(r"transistors (\d+)", st).group(1), "", " ".join(f"{k}:{v}" for k, v in sorted(mix.items()))])
    for name, lib, ties, tcount, abc in jobs:
        out = os.path.join(B, f"mini8_{name}.v")
        code, log = yosys(synth_script(lib, out, ties, **abc), os.path.join(B, f"synth_{name}.ys"))
        if code:
            sys.exit(f"yosys synthesis failed ({name}):\n{log[-2000:]}")
        stat = log[log.rfind("Printing statistics"):]
        cells = {c: int(n) for n, c in re.findall(r"^\s+(\d+)\s+[\d.E+-]*\s*(\w+)$", stat, re.M) if c in tcount}
        if not cells:
            cells = {c: int(n) for c, n in re.findall(r"^\s+(\w+)\s+(\d+)$", stat, re.M) if c in tcount}
        area = re.search(r"Chip area for (?:top )?module '\\mini8': ([\d.]+)", stat)
        flops = sum(n for c, n in cells.items() if "DFF" in c.upper() or c.startswith("sg13g2_df"))
        rows.append([name, sum(cells.values()), flops, sum(tcount[c] * n for c, n in cells.items()),
                     area.group(1) if area else "", " ".join(f"{k}:{v}" for k, v in sorted(cells.items()))])
    write_csv("synthesis.csv", rows)


def simulate():
    d = ihp()
    if not os.path.exists(os.path.join(B, "mini8_yosys_abc_ihp_sg13g2.v")):
        synth()
    nets = {
        "rtl": [RTL],
        "emergence": [CELLS, GATE],
        "yosys_abc_emergence_cells": [CELLS, os.path.join(B, "mini8_yosys_abc_emergence_cells.v")],
        "yosys_abc_ihp_sg13g2": [os.path.join(d, "sg13g2_udp.v"), os.path.join(d, "sg13g2_stdcell.v"),
                                 os.path.join(B, "mini8_yosys_abc_ihp_sg13g2.v")],
    }
    # Power-up state: unknown (x, 4-state simulation) or binary (as in
    # silicon; EMG_INIT, so only for netlists on the Emergence cells).
    runs = [(1, "x", ()), (2, "x", ()), (1, "random binary", ("EMG_INIT=$random",))]
    rows = [["netlist", "reset_cycles", "power_up_state", "cycles_traced", "result", "port_sequence_ok"]]
    for cycles, state, extra in runs:
        defs = (f"RESET_CYCLES={cycles}",) + extra
        ref = sim(f"rtl_reset{cycles}", nets["rtl"], defs)
        if cycles == 1 and not extra:
            open(os.path.join(R, "trace_rtl.csv"), "w").write(ref)
        for name, files in nets.items():
            if extra and (name == "rtl" or "ihp" in name):
                continue
            t = ref if name == "rtl" else sim(f"{name}_reset{cycles}_{state.split()[0]}", files, defs)
            if t is None:
                rows.append([name, cycles, state, "", "x on outputs after reset", ""])
                continue
            lines = t.strip().splitlines()[1:]
            seq = []
            for l in lines:
                v = int(l.split(",")[2])
                if not seq or seq[-1] != v:
                    seq.append(v)
            rows.append([name, cycles, state, len(lines), "identical to RTL" if t == ref else "DIFFERS from RTL", seq == FIB])
    write_csv("simulation.csv", rows)


def sta():
    """OpenSTA and chip::sta on the same netlists, tables and constraints."""
    d = ihp()
    tool = shutil.which("sta") or shutil.which("openroad") or sys.exit("no OpenSTA (sta or openroad) on PATH")
    ilib = os.path.join(d, "sg13g2_stdcell_typ_1p20V_25C.lib")
    yemg = os.path.join(B, "mini8_yosys_abc_emergence_cells.v")
    rows = [["design", "netlist", "liberty", "engine", "min_period_ps", "hold_slack_ps", "endpoint",
             "nets_over_table_load", "nets_over_table_slew"]]
    for design, net, lib, own in [
        ("add8", os.path.join(B, "add8_emergence.v"), ELIB, "add8_emergence_sta.txt"),
        ("mini8", GATE, ELIB, "mini8_emergence_sta.txt"),
        ("mini8", GATE, NLIB, "mini8_emergence_sta_narrow.txt"),
        ("mini8", yemg, ELIB, None),
        ("mini8", yemg, NLIB, None),
        ("mini8", os.path.join(B, "mini8_yosys_abc_ihp_sg13g2.v"), ilib, None),
    ]:
        netname = os.path.basename(net)[len(design) + 1:-2]
        libname = "ihp_sg13g2_typ_1v20_25c" if lib == ilib else os.path.basename(lib)[:-4]
        if own:
            st = open(os.path.join(R, own)).read()
            hold = float(re.search(r"hold_slack_ps (-?[\d.]+)", st).group(1))
            # Nets whose lookups left the tables, as chip::sta counts them.
            over = re.search(r"nets_outside_load (\d+) nets_outside_slew (\d+)", st).groups()
            for engine, key in [("chip::sta", "min_period_ps"), ("chip::sta worst slew", "min_period_worst_slew_ps")]:
                m = re.search(key + r" ([\d.]+)(?: \(endpoint (.*)\))?", st)
                ep = m.group(2) or re.search(r"^endpoint (.*)", st, re.M).group(1)
                rows.append([design, netname, libname, engine, float(m.group(1)), hold, ep, *map(int, over)])
        env = dict(os.environ, LIB=lib, NETLIST=net, TOP=design)
        out = run([tool, "-no_init", "-exit", os.path.join(HERE, "sta.tcl")], env=env)
        tag = f"{design}_{netname}_{libname}"
        open(os.path.join(B, f"opensta_{tag}.txt"), "w").write(out)
        if netname == "emergence" and design == "mini8":
            open(os.path.join(R, f"opensta_{tag}.txt"), "w").write(out[out.index("period_ns"):])
        period = float(re.search(r"^period_ns ([\d.]+)", out, re.M).group(1))
        setup, hold = (float(x) for x in re.findall(r"^worst slack (-?[\d.]+)", out, re.M)[:2])
        # Violators of the Liberty's max_capacitance and max_transition.
        checks = out.split("== limits")[1]
        cap = checks.split("max capacitance")[1] if "max capacitance" in checks else ""
        slew = checks.split("max capacitance")[0].split("max slew")[1] if "max slew" in checks else ""
        over = [len(re.findall(r"\(VIOLATED\)", x)) for x in (cap, slew)]
        rows.append([design, netname, libname, "OpenSTA", round((period - setup) * 1e3, 2), round(hold * 1e3, 2),
                     re.search(r"^Endpoint: (\S+)", out, re.M).group(1), *over])
    write_csv("timing.csv", rows)


def load():
    """mini8_load after fan-out repair: Yosys proves it equal to its RTL (the
    strict proof fails the run otherwise), each of three tree inverters made
    pass-through (a polarity error) must leave the proof with unproven cells
    (the run fails otherwise), and OpenSTA times it on the same tables as
    chip::sta's worst slew."""
    run(["cargo", "run", "-q", "--release", "-p", "chip", "--example", "export_eda", "--", LOAD, B], cwd=FLUID)
    shutil.copy(os.path.join(B, "mini8_load_emergence_sta.txt"), os.path.join(R, "mini8_load_emergence_sta.txt"))
    gate = os.path.join(B, "mini8_load_emergence.v")
    found, proven, unproven = prove(gate, "load", strict=True, rtl=LOAD, top="mini8_load")
    rows = [["check", "result"], ["Yosys equiv_induct", f"{proven} of {found} proven"]]
    # Tree inverters drive the nets numbered after synthesis's own.
    text = open(gate).read().splitlines()
    first = int(re.search(r"tree_nets_from emg_n(\d+)", open(os.path.join(R, "mini8_load_emergence_sta.txt")).read()).group(1))
    tree = [i for i, l in enumerate(text) if re.match(r"\s+EMG_INV ", l) and int(re.search(r"\.Y\(emg_n(\d+)\)", l).group(1)) >= first]
    caught = 0
    for i in random.Random(1).sample(tree, 3):
        a, y = re.search(r"\.A\(([^)]+)\)", text[i]).group(1), re.search(r"\.Y\(([^)]+)\)", text[i]).group(1)
        mut = list(text)
        mut[i] = f"  assign {y} = {a};"
        path = os.path.join(B, "mutant_load.v")
        open(path, "w").write("\n".join(mut) + "\n")
        caught += prove(path, "mutant_load", rtl=LOAD, top="mini8_load")[2] > 0
    if caught < 3:
        sys.exit(f"only {caught} of 3 tree-inverter mutants left the proof unproven")
    rows.append([f"3 of {len(tree)} tree inverters made pass-through", f"{caught} of 3 leave unproven cells"])
    tool = shutil.which("sta") or shutil.which("openroad") or sys.exit("no OpenSTA (sta or openroad) on PATH")
    env = dict(os.environ, LIB=ELIB, NETLIST=gate, TOP="mini8_load")
    out = run([tool, "-no_init", "-exit", os.path.join(HERE, "sta.tcl")], env=env)
    open(os.path.join(R, "opensta_mini8_load_emergence_1v20_300k.txt"), "w").write(out[out.index("period_ns"):])
    period = float(re.search(r"^period_ns ([\d.]+)", out, re.M).group(1))
    setup, hold = (float(x) for x in re.findall(r"^worst slack (-?[\d.]+)", out, re.M)[:2])
    st = open(os.path.join(R, "mini8_load_emergence_sta.txt")).read()
    worst = float(re.search(r"min_period_worst_slew_ps ([\d.]+)", st).group(1))
    rows.append(["min period, chip::sta worst slew (ps)", worst])
    rows.append(["min period, OpenSTA (ps)", round((period - setup) * 1e3, 2)])
    rows.append(["hold slack, OpenSTA (ps)", round(hold * 1e3, 2)])
    write_csv("mini8_load.csv", rows)


def tools():
    sta = shutil.which("sta")
    v = [run(["yosys", "-V"]).strip(), run(["iverilog", "-V"]).splitlines()[0],
         "OpenSTA " + run([sta, "-version"]).strip() if sta else run(["openroad", "-version"]).strip(),
         "IHP SG13G2 " + open(os.path.join(HERE, "fetch_ihp.sh")).read().split("REV=")[1].split()[0]]
    open(os.path.join(R, "tools.txt"), "w").write("\n".join(v) + "\n")


def main():
    os.makedirs(B, exist_ok=True)
    os.makedirs(R, exist_ok=True)
    tools()
    steps = {"export": export, "equiv": equiv, "synth": synth, "sim": simulate, "sta": sta, "load": load}
    want = sys.argv[1:] or ["all"]
    for s in (list(steps) if want == ["all"] else want):
        steps[s]()


if __name__ == "__main__":
    main()
