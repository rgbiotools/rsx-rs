// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Synthetic batches that the benchmarks of the CPU and of the GPU share.

use std::io;

use rsx_core::compute_backend::AssociationCounts;
use rsx_core::io::table_io::TableHeader;
use rsx_core::marker::Marker;
use rsx_core::source::MarkerStream;

/// Counts that run through all pairs of the two groups in a mixed order.
pub fn counts(markers: usize, total_group1: u32, total_group2: u32) -> Vec<AssociationCounts> {
    (0..markers)
        .map(|index| AssociationCounts {
            group1: (index as u32).wrapping_mul(17) % (total_group1 + 1),
            group2: (index as u32).wrapping_mul(29) % (total_group2 + 1),
        })
        .collect()
}

/// Depths of one marker for each row. With `carriers = 1` nearly every individual has reads
/// of it, with `carriers = 4` one individual in four.
pub fn depths(markers: usize, individuals: usize, carriers: usize) -> Vec<Vec<u16>> {
    (0..markers)
        .map(|marker| {
            (0..individuals)
                .map(|individual| {
                    if (marker + individual).is_multiple_of(carriers) {
                        ((marker * 7 + individual * 13) % 41) as u16
                    } else {
                        0
                    }
                })
                .collect()
        })
        .collect()
}

/// A depth table in memory that hands over its markers one by one, on one thread.
pub struct InMemory {
    header: TableHeader,
    groups: Vec<String>,
    markers: Vec<Marker>,
}

impl InMemory {
    /// Take the depths of [`depths`] as the rows of a table.
    pub fn new(rows: &[Vec<u16>], individuals: usize) -> Self {
        let mut columns = vec!["id".to_owned(), "sequence".to_owned()];
        columns.extend((0..individuals).map(|individual| format!("ind{individual}")));
        let markers = rows
            .iter()
            .map(|row| {
                let mut marker = Marker::new(individuals as u16);
                for (individual, &depth) in row.iter().enumerate() {
                    marker.individual_depths[individual] = depth;
                    if depth > 0 {
                        marker.presence.set(individual);
                        marker.n_individuals += 1;
                    }
                }
                marker
            })
            .collect();
        Self {
            header: TableHeader {
                n_markers: rows.len() as u64,
                n_individuals: individuals as u16,
                columns,
            },
            groups: vec![String::new(); individuals + 2],
            markers,
        }
    }
}

impl MarkerStream for InMemory {
    fn header(&self) -> &TableHeader {
        &self.header
    }

    fn groups(&self) -> &[String] {
        &self.groups
    }

    fn count_markers(&self) -> io::Result<u64> {
        Ok(self.markers.len() as u64)
    }

    fn for_each<F>(&self, f: F) -> io::Result<()>
    where
        F: FnMut(&Marker),
    {
        self.markers.iter().for_each(f);
        Ok(())
    }

    #[cfg(feature = "parallel")]
    fn par_for_each<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(&Marker) + Send + Sync,
    {
        self.markers.iter().for_each(f);
        Ok(())
    }

    #[cfg(feature = "parallel")]
    fn par_fold_reduce<Acc, Fold, Reduce>(
        &self,
        init: Acc,
        fold: Fold,
        _reduce: Reduce,
    ) -> io::Result<Acc>
    where
        Acc: Send + Sync + Clone,
        Fold: Fn(&mut Acc, &Marker) + Send + Sync + Clone,
        Reduce: Fn(Acc, Acc) -> Acc + Send + Sync,
    {
        let mut total = init;
        for marker in &self.markers {
            fold(&mut total, marker);
        }
        Ok(total)
    }
}
