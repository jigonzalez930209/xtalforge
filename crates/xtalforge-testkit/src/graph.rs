//! Bond-graph and set comparison (Task 24.0.3).

use std::collections::BTreeSet;
use std::fmt::Display;

/// An undirected simple graph over `0..n`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Graph {
    order: usize,
    edges: BTreeSet<(usize, usize)>,
}

impl Graph {
    /// Creates a graph with `order` vertices and no edges.
    #[must_use]
    pub fn new(order: usize) -> Self {
        Self {
            order,
            edges: BTreeSet::new(),
        }
    }

    /// Number of vertices.
    #[must_use]
    pub fn order(&self) -> usize {
        self.order
    }

    /// Sorted edge set with `i < j`.
    #[must_use]
    pub fn edges(&self) -> &BTreeSet<(usize, usize)> {
        &self.edges
    }

    /// Adds an undirected edge; self-loops and duplicates are ignored.
    ///
    /// # Errors
    ///
    /// Returns a message when an endpoint is out of range.
    pub fn add_edge(&mut self, a: usize, b: usize) -> Result<(), String> {
        if a >= self.order || b >= self.order {
            return Err(format!(
                "edge ({a}, {b}) is outside a graph of order {}",
                self.order
            ));
        }
        if a != b {
            self.edges.insert(if a < b { (a, b) } else { (b, a) });
        }
        Ok(())
    }

    fn degree(&self, vertex: usize) -> usize {
        self.edges
            .iter()
            .filter(|(a, b)| *a == vertex || *b == vertex)
            .count()
    }

    fn adjacent(&self, a: usize, b: usize) -> bool {
        self.edges.contains(&(a.min(b), a.max(b)))
    }
}

/// Decides graph isomorphism by degree-pruned backtracking.
///
/// Intended for bond graphs and quotient nets of test-size molecules; the
/// worst case is exponential, as isomorphism is GI-complete.
#[must_use]
pub fn isomorphic(a: &Graph, b: &Graph) -> bool {
    if a.order != b.order || a.edges.len() != b.edges.len() {
        return false;
    }
    let degree_a = (0..a.order).map(|v| a.degree(v)).collect::<Vec<_>>();
    let degree_b = (0..b.order).map(|v| b.degree(v)).collect::<Vec<_>>();
    let mut sorted_a = degree_a.clone();
    let mut sorted_b = degree_b.clone();
    sorted_a.sort_unstable();
    sorted_b.sort_unstable();
    if sorted_a != sorted_b {
        return false;
    }
    let mut mapping = vec![usize::MAX; a.order];
    let mut used = vec![false; b.order];
    search(a, b, &degree_a, &degree_b, 0, &mut mapping, &mut used)
}

fn search(
    a: &Graph,
    b: &Graph,
    degree_a: &[usize],
    degree_b: &[usize],
    vertex: usize,
    mapping: &mut [usize],
    used: &mut [bool],
) -> bool {
    if vertex == a.order {
        return true;
    }
    for candidate in 0..b.order {
        if used[candidate] || degree_a[vertex] != degree_b[candidate] {
            continue;
        }
        let mut consistent = true;
        for (other, mapped) in mapping.iter().enumerate().take(vertex) {
            let mapped = *mapped;
            if a.adjacent(vertex, other) != b.adjacent(candidate, mapped) {
                consistent = false;
                break;
            }
        }
        if !consistent {
            continue;
        }
        mapping[vertex] = candidate;
        used[candidate] = true;
        if search(a, b, degree_a, degree_b, vertex + 1, mapping, used) {
            return true;
        }
        used[candidate] = false;
        mapping[vertex] = usize::MAX;
    }
    false
}

/// Compares two sorted-with-duplicates sets and reports both differences.
///
/// # Errors
///
/// Returns a message listing expected-but-missing and unexpected values.
pub fn compare_sets<T: Ord + Display + Clone>(expected: &[T], actual: &[T]) -> Result<(), String> {
    let mut expected_sorted = expected.to_vec();
    let mut actual_sorted = actual.to_vec();
    expected_sorted.sort();
    actual_sorted.sort();
    if expected_sorted == actual_sorted {
        return Ok(());
    }
    let missing = difference(&expected_sorted, &actual_sorted);
    let extra = difference(&actual_sorted, &expected_sorted);
    Err(format!(
        "set differs: missing [{}], extra [{}]",
        join(&missing),
        join(&extra)
    ))
}

fn difference<T: Ord + Clone>(left: &[T], right: &[T]) -> Vec<T> {
    let mut remaining = right.to_vec();
    let mut result = Vec::new();
    for value in left {
        if let Some(position) = remaining.iter().position(|other| other == value) {
            remaining.remove(position);
        } else {
            result.push(value.clone());
        }
    }
    result
}

fn join<T: Display>(values: &[T]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

/// Fails the calling test unless the graphs are isomorphic.
pub fn assert_isomorphic(a: &Graph, b: &Graph) {
    if !isomorphic(a, b) {
        crate::fail(format!(
            "graphs are not isomorphic: {} vs {} edges, orders {} vs {}",
            a.edges.len(),
            b.edges.len(),
            a.order,
            b.order
        ));
    }
}

/// Fails the calling test when the sets differ.
pub fn assert_sets_equal<T: Ord + Display + Clone>(expected: &[T], actual: &[T]) {
    if let Err(message) = compare_sets(expected, actual) {
        crate::fail(message);
    }
}
