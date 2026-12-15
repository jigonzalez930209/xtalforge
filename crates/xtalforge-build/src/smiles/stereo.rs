//! Tetrahedral ligand ordering and parity for SMILES round trips.

/// One ligand in the canonical tetrahedral order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Ligand {
    /// An implicit hydrogen in a bracket atom.
    Hydrogen,
    /// A bonded neighbour atom index.
    Atom(usize),
}

/// A ligand while the SMILES is still being parsed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum ParsedLigand {
    /// An implicit hydrogen in a bracket atom.
    Hydrogen,
    /// A bonded neighbour atom index.
    Atom(usize),
    /// A ring-closure bond whose partner has not been read yet.
    Ring(String),
}

/// Builds the initial ligand list of a newly parsed atom.
pub(crate) fn initial_ligands(previous: Option<usize>, hydrogens: u8) -> Vec<ParsedLigand> {
    let mut ligands = Vec::new();
    if let Some(previous) = previous {
        ligands.push(ParsedLigand::Atom(previous));
    }
    if hydrogens > 0 {
        ligands.push(ParsedLigand::Hydrogen);
    }
    ligands
}

/// Canonical tetrahedral order: implicit hydrogen first, then sorted neighbours.
pub(crate) fn canonical_ligands(
    hydrogens: u8,
    neighbours: impl IntoIterator<Item = usize>,
) -> Vec<Ligand> {
    let mut neighbours: Vec<usize> = neighbours.into_iter().collect();
    neighbours.sort_unstable();
    neighbours.dedup();
    let mut ligands = Vec::with_capacity(neighbours.len() + usize::from(hydrogens > 0));
    if hydrogens > 0 {
        ligands.push(Ligand::Hydrogen);
    }
    ligands.extend(neighbours.into_iter().map(Ligand::Atom));
    ligands
}

/// Resolves a ring-closure placeholder at the opening atom and appends the
/// closing bond position at the closing atom.
pub(crate) fn resolve_ring(
    orders: &mut [Vec<ParsedLigand>],
    opening: usize,
    key: &str,
    closing: usize,
) {
    if let Some(list) = orders.get_mut(opening) {
        for ligand in list {
            if matches!(ligand, ParsedLigand::Ring(name) if name == key) {
                *ligand = ParsedLigand::Atom(closing);
            }
        }
    }
    if let Some(list) = orders.get_mut(closing) {
        list.push(ParsedLigand::Atom(opening));
    }
}

/// Converts a raw `@`/`@@` bit from the source order into canonical parity.
pub(crate) fn canonical_parity(
    raw: bool,
    original: &[ParsedLigand],
    canonical: &[Ligand],
) -> Option<bool> {
    let original: Vec<Ligand> = original
        .iter()
        .filter_map(|ligand| match ligand {
            ParsedLigand::Hydrogen => Some(Ligand::Hydrogen),
            ParsedLigand::Atom(index) => Some(Ligand::Atom(*index)),
            ParsedLigand::Ring(_) => None,
        })
        .collect();
    ligand_parity(&original, canonical).map(|odd| raw ^ odd)
}

/// Returns whether the permutation taking `first` to `second` is odd.
pub(crate) fn ligand_parity(first: &[Ligand], second: &[Ligand]) -> Option<bool> {
    if first.len() != second.len() {
        return None;
    }
    let mut positions = Vec::with_capacity(second.len());
    for ligand in second {
        let position = first.iter().position(|candidate| candidate == ligand)?;
        if positions.contains(&position) {
            return None;
        }
        positions.push(position);
    }
    let mut odd = false;
    for (left_index, left) in positions.iter().enumerate() {
        for right in positions.iter().skip(left_index + 1) {
            if left > right {
                odd = !odd;
            }
        }
    }
    Some(odd)
}
