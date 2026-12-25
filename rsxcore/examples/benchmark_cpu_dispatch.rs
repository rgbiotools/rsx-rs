// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Time one CPU core with every marker worked out anew, and with the code of the commands.
//!
//! Usage: `benchmark_cpu_dispatch [markers] [chisq|fisher|gtest|gram|sparse-gram] [rounds]`
//!
//! For the tests, `anew` calculates the p-value of each marker, and `rsx` is the CPU
//! backend, which calculates each pair of group counts once and looks it up for every
//! further marker with the same counts. The dispatch over the test methods is a small part
//! of both, so this program does not measure it.
//!
//! For the products of a PCA of 48 individuals, `anew` is the plain loop over all pairs, and
//! `rsx` is the pass of `rsx pca`, which adds integers and skips the zeros of sparse rows.
//! `gram` has reads in nearly every individual, `sparse-gram` in one of four.

use std::error::Error;
use std::time::Instant;

use rsx_core::commands::pca::accumulate_gram_streaming;
use rsx_core::compute_backend::{GramAccumulator, PValueBackend, compute_p_batch_with_metrics};
use rsx_core::test_method::{TestMethod, compute_p};

mod panels;

const INDIVIDUALS: usize = 48;

fn argument(position: usize, fallback: &str) -> String {
    std::env::args()
        .nth(position)
        .unwrap_or_else(|| fallback.to_owned())
}

/// Print the two times in seconds.
fn report(name: &str, markers: usize, round: usize, anew: f64, rsx: f64) {
    println!(
        "{name} {markers} markers, round {round}: anew={anew:.6}s rsx={rsx:.6}s ratio={:.2}",
        rsx / anew
    );
}

fn time_test(name: &str, markers: usize, rounds: usize) -> Result<(), Box<dyn Error>> {
    let test = TestMethod::parse_str(name)?;
    let (t1, t2) = (INDIVIDUALS as u32 / 2, INDIVIDUALS as u32 / 2);
    let counts = panels::counts(markers, t1, t2);
    for round in 1..=rounds {
        let started = Instant::now();
        let anew: Vec<f64> = counts
            .iter()
            .map(|c| compute_p(test, c.group1, c.group2, t1, t2))
            .collect();
        let anew_seconds = started.elapsed().as_secs_f64();
        let rsx = compute_p_batch_with_metrics(PValueBackend::Cpu, test, &counts, t1, t2)?;
        assert_eq!(anew.as_slice(), rsx.p_values.try_as_slice()?);
        report(
            name,
            markers,
            round,
            anew_seconds,
            rsx.metrics.total_seconds,
        );
    }
    Ok(())
}

fn time_gram(
    name: &str,
    carriers: usize,
    markers: usize,
    rounds: usize,
) -> Result<(), Box<dyn Error>> {
    let rows = panels::depths(markers, INDIVIDUALS, carriers);
    let table = panels::InMemory::new(&rows, INDIVIDUALS);
    for round in 1..=rounds {
        let started = Instant::now();
        let mut accumulator = GramAccumulator::new(PValueBackend::Cpu, INDIVIDUALS)?;
        for row in &rows {
            accumulator.push(row)?;
        }
        let (anew, _, _) = accumulator.finish()?;
        let anew_seconds = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let (rsx, _, _) = accumulate_gram_streaming(&table, INDIVIDUALS, PValueBackend::Cpu)?;
        let rsx_seconds = started.elapsed().as_secs_f64();
        assert_eq!(anew, rsx);
        report(name, markers, round, anew_seconds, rsx_seconds);
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let markers = argument(1, "10000000").parse()?;
    let name = argument(2, "chisq");
    let rounds = argument(3, "3").parse()?;
    match name.as_str() {
        "gram" => time_gram(&name, 1, markers, rounds),
        "sparse-gram" => time_gram(&name, 4, markers, rounds),
        test => time_test(test, markers, rounds),
    }
}
