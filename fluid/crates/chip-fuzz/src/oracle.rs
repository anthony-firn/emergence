//! External oracles, all simulated by Icarus Verilog against the RTL
//! interpreter's trace:
//!
//! * `icarus`: the RTL itself;
//! * `yosys`: Yosys's own synthesis of it (`synth -flatten`);
//! * `netlist`: Emergence's gate netlist as structural Verilog on behavioural
//!   cell models, written by `chip/examples/export_eda.rs` (an independent
//!   gate-level simulator for the netlist `GateNet::eval` checks in process).
//!
//! The first two share nothing with `chip`, so they test what the
//! in-process comparison cannot: the one parser and the one set of width
//! rules that both the interpreter and synthesis use.
//!
//! Icarus is four-state. The testbench asserts reset in cycle 0, so cycle 0
//! (registers still x) is not compared for sequential designs; after that,
//! any x or z on an output is itself a mismatch. Emergence's netlist powers
//! up with binary random flip-flops (`EMG_INIT=$random`): from all-x it can
//! need a second reset cycle (resynthesis can put other state bits ahead of
//! the reset in a cone; PR #4), a known difference not re-tested here.

use std::path::{Path, PathBuf};
use std::process::Command;

use chip::rtl::{Dir, Module};

use crate::sim::{data_inputs, mask, rtl_trace, Stimulus};

pub struct Oracle {
    pub icarus: bool,
    pub yosys: bool,
    /// The `export_eda` example, when Emergence's netlist is simulated.
    pub netlist: Option<PathBuf>,
    /// The fan-out repair limit (fF) given to `export_eda`, as the campaign's
    /// `Plan::with_max_load_ff`; `None` for the default.
    pub max_load_ff: Option<f64>,
    dir: PathBuf,
    simcells: Option<PathBuf>,
}

fn run(cmd: &str, args: &[&str]) -> Result<String, String> {
    // Bounded: a tool that hangs fails the case instead of the campaign.
    let out = Command::new("timeout").arg("60").arg(cmd).args(args).output().map_err(|e| format!("{cmd}: {e}"))?;
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    if !out.status.success() {
        return Err(format!("{cmd} {}: {}\n{}{}", args.join(" "), out.status, text, String::from_utf8_lossy(&out.stderr)));
    }
    Ok(text)
}

impl Oracle {
    pub fn new(icarus: bool, yosys: bool, netlist: bool) -> Result<Oracle, String> {
        run("iverilog", &["-V"]).map_err(|e| format!("Icarus Verilog is needed for the oracle: {e}"))?;
        let netlist = if netlist {
            // Next to this binary unless CHIP_EXPORT_EDA says otherwise.
            let exe = std::env::var_os("CHIP_EXPORT_EDA").map(PathBuf::from).or_else(|| Some(std::env::current_exe().ok()?.parent()?.join("examples/export_eda")));
            match exe {
                Some(p) if p.exists() => Some(p),
                _ => return Err("the netlist oracle needs `cargo build -p chip --example export_eda` (same profile) or CHIP_EXPORT_EDA".into()),
            }
        } else {
            None
        };
        let mut simcells = None;
        if yosys {
            run("yosys", &["-V"]).map_err(|e| format!("Yosys is needed for the oracle: {e}"))?;
            let dat = run("yosys-config", &["--datdir"]).map(|s| s.trim().to_string()).unwrap_or_else(|_| "/usr/share/yosys".into());
            simcells = Some(Path::new(&dat).join("simcells.v"));
        }
        Ok(Oracle { icarus, yosys, netlist, max_load_ff: None, dir: scratch_dir()?, simcells })
    }

    fn path(&self, f: &str) -> String {
        self.dir.join(f).to_string_lossy().into_owned()
    }

    /// Compare the RTL interpreter's outputs with each enabled simulation of
    /// `src`. Any difference is class `oracle` (the report names which
    /// simulation); a tool failing is `oracle-error`.
    pub fn compare(&self, m: &Module, src: &str, stim: &Stimulus) -> Result<(), (&'static str, String)> {
        let want = rtl_trace(m, stim).map_err(|e| ("rtl", e))?;
        let outs: Vec<(String, usize)> = m.ports.iter().filter(|p| p.dir == Dir::Output).map(|p| (p.name.clone(), p.width)).collect();
        let skip_first = !m.regs.is_empty();
        std::fs::write(self.path("dut.v"), src).map_err(|e| ("oracle-error", e.to_string()))?;
        std::fs::write(self.path("tb.v"), testbench(m, stim, &outs)).map_err(|e| ("oracle-error", e.to_string()))?;
        // (name, iverilog arguments before the testbench, files after it)
        let mut sims: Vec<(&'static str, Vec<String>, Vec<String>)> = Vec::new();
        if self.icarus {
            sims.push(("icarus", vec![], vec![self.path("dut.v")]));
        }
        if let Some(exe) = &self.netlist {
            let out = self.path("emg");
            // The same fan-out repair as the in-process netlist: the same
            // number, printed exactly (shortest round trip), the same plan.
            let mut args = vec![self.path("dut.v"), out.clone()];
            if let Some(ff) = self.max_load_ff {
                args.extend(["--max-load-ff".into(), format!("{ff}")]);
            }
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            run(&exe.to_string_lossy(), &args).map_err(|e| ("oracle-error", format!("export_eda: {e}")))?;
            sims.push(("netlist", vec!["-DEMG_INIT=$random".into()], vec![format!("{out}/{}_emergence.v", m.name), format!("{out}/emergence_cells.v")]));
        }
        if self.yosys {
            let script = format!("read_verilog {}; synth -flatten -top {}; write_verilog -noattr {}", self.path("dut.v"), m.name, self.path("syn.v"));
            run("yosys", &["-q", "-p", &script]).map_err(|e| ("oracle-error", format!("yosys: {e}")))?;
            let mut files = vec![self.path("syn.v")];
            if let Some(s) = &self.simcells {
                files.push("-l".into());
                files.push(s.to_string_lossy().into_owned());
            }
            sims.push(("yosys", vec![], files));
        }
        let mut differ = Vec::new();
        'sims: for (class, flags, files) in sims {
            let vvp = self.path(&format!("{class}.vvp"));
            let mut args: Vec<&str> = vec!["-g2005", "-o", &vvp];
            args.extend(flags.iter().map(|s| s.as_str()));
            let tb = self.path("tb.v");
            args.push(&tb);
            args.extend(files.iter().map(|s| s.as_str()));
            run("iverilog", &args).map_err(|e| ("oracle-error", format!("{class}: {e}")))?;
            let text = run("vvp", &["-n", &vvp]).map_err(|e| ("oracle-error", format!("{class}: {e}")))?;
            let got: Vec<Vec<&str>> = text.lines().filter_map(|l| l.strip_prefix("T ")).map(|l| l.split_whitespace().collect()).collect();
            if got.len() != want.len() {
                return Err(("oracle-error", format!("{class}: {} cycles printed, {} expected\n{text}", got.len(), want.len())));
            }
            for (cycle, (g, w)) in got.iter().zip(&want).enumerate() {
                if skip_first && cycle == 0 {
                    continue;
                }
                for ((name, width), bits) in outs.iter().zip(g) {
                    let ours = w.outs[name] & mask(*width);
                    let theirs = u128::from_str_radix(bits, 2).ok();
                    if theirs != Some(ours) {
                        differ.push(format!("cycle {cycle}: output {name} is {bits} in {class}, {ours:0width$b} in the RTL interpreter", width = *width));
                        continue 'sims;
                    }
                }
            }
        }
        if differ.is_empty() { Ok(()) } else { Err(("oracle", differ.join("; "))) }
    }
}

/// A new private directory (mode 0700) under the temp dir: never one that
/// already exists, so another user cannot plant files in it.
fn scratch_dir() -> Result<PathBuf, String> {
    use std::os::unix::fs::DirBuilderExt;
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.subsec_nanos()).unwrap_or(0);
    for k in 0..100u32 {
        let dir = std::env::temp_dir().join(format!("chip-fuzz-{}-{:08x}", std::process::id(), nanos.wrapping_add(k.wrapping_mul(0x9E37_79B9))));
        match std::fs::DirBuilder::new().mode(0o700).create(&dir) {
            Ok(()) => return Ok(dir),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(format!("{}: {e}", dir.display())),
        }
    }
    Err("no free scratch directory".into())
}

impl Drop for Oracle {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn decl(kind: &str, w: usize, name: &str) -> String {
    if w == 1 { format!("  {kind} {name};\n") } else { format!("  {kind} [{}:0] {name};\n", w - 1) }
}

/// A testbench applying `stim` (its `init` is ignored: Icarus starts at x),
/// printing `T` and every output in binary once per cycle, before the edge.
pub fn testbench(m: &Module, stim: &Stimulus, outs: &[(String, usize)]) -> String {
    let ins = data_inputs(m);
    let mut tb = String::from("`timescale 1ns/1ns\nmodule tb;\n");
    let clk = m.clock.clone();
    if let Some(c) = &clk {
        tb.push_str(&format!("  reg {c} = 1'b0;\n"));
    }
    for (n, w) in &ins {
        tb.push_str(&decl("reg", *w, n));
    }
    for (n, w) in outs {
        tb.push_str(&decl("wire", *w, n));
    }
    let conns: Vec<String> = m.ports.iter().map(|p| format!(".{0}({0})", p.name)).collect();
    tb.push_str(&format!("  {} dut({});\n  initial begin\n", m.name, conns.join(", ")));
    let fmt = vec!["%b"; outs.len()].join(" ");
    let names: Vec<&str> = outs.iter().map(|o| o.0.as_str()).collect();
    for c in &stim.cycles {
        for ((n, w), v) in ins.iter().zip(c) {
            tb.push_str(&format!("    {n} = {w}'h{:x};\n", v & mask(*w)));
        }
        tb.push_str(&format!("    #1 $display(\"T {fmt}\", {});\n", names.join(", ")));
        if let Some(c) = &clk {
            tb.push_str(&format!("    {c} = 1'b1; #1 {c} = 1'b0;\n"));
        }
    }
    tb.push_str("    $finish;\n  end\nendmodule\n");
    tb
}
