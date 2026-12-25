// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Compare the direct scalar call with the dispatched one on the CPU path.
//!
//! Usage: `benchmark_cpu_dispatch [markers] [chisq|fisher|gtest] [rounds]`
//!
//! The direct call works out every marker anew. The dispatched one works out
//! each pair of group counts once and looks it up for every further marker with
//! the same counts. The ratio shows what this saves on one core, and that the
//! dispatch over the test methods costs nothing.

use std::time::Instant;

use rsx_core::compute_backend::{AssociationCounts, PValueBackend, compute_p_batch_with_metrics};
use rsx_core::test_method::{TestMethod, compute_p};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let markers: usize = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "10000000".into())
        .parse()?;
    let name = std::env::args().nth(2).unwrap_or_else(|| "chisq".into());
    let test = TestMethod::parse_str(&name)?;
    let rounds: usize = std::env::args()
        .nth(3)
        .unwrap_or_else(|| "3".into())
        .parse()?;
    let (t1, t2) = (24u32, 24u32);
    let counts: Vec<_> = (0..markers)
        .map(|i| AssociationCounts {
            group1: (i as u32).wrapping_mul(17) % (t1 + 1),
            group2: (i as u32).wrapping_mul(29) % (t2 + 1),
        })
        .collect();

    for round in 1..=rounds {
        let started = Instant::now();
        let direct: Vec<f64> = counts
            .iter()
            .map(|c| compute_p(test, c.group1, c.group2, t1, t2))
            .collect();
        let direct_seconds = started.elapsed().as_secs_f64();

        let dispatched = compute_p_batch_with_metrics(PValueBackend::Cpu, test, &counts, t1, t2)?;
        let dispatched_seconds = dispatched.metrics.total_seconds;

        assert_eq!(direct.len(), dispatched.p_values.try_as_slice()?.len());
        println!(
            "{name} {markers} markers, round {round}: direct={direct_seconds:.6}s dispatched={dispatched_seconds:.6}s ratio={:.2}",
            dispatched_seconds / direct_seconds
        );
    }
    Ok(())
}
