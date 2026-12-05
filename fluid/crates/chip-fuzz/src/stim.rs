//! Random stimulus for a fixed design: an initial register state and a
//! sequence of input vectors, with resets now and then.

use proptest::prelude::*;

use chip::rtl::Module;

use crate::designs::reset_level;
use crate::sim::{data_inputs, mask, registers, Stimulus};

/// A value for a `w`-bit port: mostly uniform, sometimes an edge value
/// (zero, all ones, one bit set).
pub fn port_value(w: usize) -> BoxedStrategy<u128> {
    let m = mask(w);
    prop_oneof![
        6 => any::<u128>().prop_map(move |v| v & m),
        1 => Just(0u128),
        1 => Just(m),
        1 => (0..w).prop_map(|k| 1u128 << k),
    ]
    .boxed()
}

/// Stimulus of 1..=`max_cycles` cycles. A 1-bit input named like a reset is
/// asserted one cycle in `reset_one_in` (never, for 0); with `from_reset` it
/// is also asserted in cycle 0, so the run starts from the reset state.
pub fn stimulus(m: &Module, max_cycles: usize, from_reset: bool, reset_one_in: u32) -> impl Strategy<Value = Stimulus> {
    let ins = data_inputs(m);
    let per_cycle: Vec<BoxedStrategy<u128>> = ins
        .iter()
        .map(|(n, w)| match (w, reset_level(n)) {
            (1, Some(on)) if reset_one_in <= 1 => Just(if reset_one_in == 0 { 1 - on } else { on }).boxed(),
            (1, Some(on)) => prop_oneof![reset_one_in - 1 => Just(1 - on), 1 => Just(on)].boxed(),
            _ => port_value(*w),
        })
        .collect();
    let resets: Vec<(usize, u128)> = ins.iter().enumerate().filter_map(|(i, (n, w))| if *w == 1 { reset_level(n).map(|on| (i, on)) } else { None }).collect();
    let init: Vec<BoxedStrategy<u128>> = registers(m).iter().map(|(_, w)| port_value(*w)).collect();
    (init, prop::collection::vec(per_cycle, 1..=max_cycles)).prop_map(move |(init, mut cycles)| {
        if from_reset {
            for &(i, on) in &resets {
                cycles[0][i] = on;
            }
        }
        Stimulus { init, cycles }
    })
}
