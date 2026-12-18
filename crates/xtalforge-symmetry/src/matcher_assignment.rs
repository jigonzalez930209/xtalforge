//! Hungarian linear assignment for the structure matcher.

/// Solves a square minimum-cost assignment and returns the column per row.
pub(crate) fn hungarian(cost: &[Vec<f64>]) -> Vec<usize> {
    let n = cost.len();
    if n == 0 {
        return Vec::new();
    }
    let mut u = vec![0.0_f64; n + 1];
    let mut v = vec![0.0_f64; n + 1];
    let mut p = vec![0_usize; n + 1];
    let mut way = vec![0_usize; n + 1];
    for row in 1..=n {
        if let Some(slot) = p.get_mut(0) {
            *slot = row;
        }
        let mut column = 0_usize;
        let mut minimum = vec![f64::INFINITY; n + 1];
        let mut used = vec![false; n + 1];
        loop {
            if let Some(slot) = used.get_mut(column) {
                *slot = true;
            }
            let current_row = p.get(column).copied().unwrap_or(0);
            let mut delta = f64::INFINITY;
            let mut next_column = 0_usize;
            for candidate in 1..=n {
                if used.get(candidate).copied().unwrap_or(false) {
                    continue;
                }
                let value = cost
                    .get(current_row.saturating_sub(1))
                    .and_then(|row| row.get(candidate.saturating_sub(1)))
                    .copied()
                    .unwrap_or(0.0)
                    - u.get(current_row).copied().unwrap_or(0.0)
                    - v.get(candidate).copied().unwrap_or(0.0);
                if let Some(slot) = minimum.get_mut(candidate) {
                    if value < *slot {
                        *slot = value;
                        if let Some(position) = way.get_mut(candidate) {
                            *position = column;
                        }
                    }
                    if *slot < delta {
                        delta = *slot;
                        next_column = candidate;
                    }
                }
            }
            for candidate in 0..=n {
                if used.get(candidate).copied().unwrap_or(false) {
                    let paired = p.get(candidate).copied().unwrap_or(0);
                    if let Some(slot) = u.get_mut(paired) {
                        *slot += delta;
                    }
                    if let Some(slot) = v.get_mut(candidate) {
                        *slot -= delta;
                    }
                } else if let Some(slot) = minimum.get_mut(candidate) {
                    *slot -= delta;
                }
            }
            column = next_column;
            if p.get(column).copied().unwrap_or(0) == 0 {
                break;
            }
        }
        while column != 0 {
            let previous = way.get(column).copied().unwrap_or(0);
            let paired = p.get(previous).copied().unwrap_or(0);
            if let Some(slot) = p.get_mut(column) {
                *slot = paired;
            }
            column = previous;
        }
    }
    let mut assignment = vec![0_usize; n];
    for column in 1..=n {
        let row = p.get(column).copied().unwrap_or(0);
        if row >= 1
            && row <= n
            && let Some(slot) = assignment.get_mut(row - 1)
        {
            *slot = column - 1;
        }
    }
    assignment
}
