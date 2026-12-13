//! SMILES graph parser (Task 6.1.1).

use serde::{Deserialize, Serialize};
use xtalforge_core::Error;

/// One atom of a parsed SMILES graph.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SmilesAtom {
    /// Element symbol.
    pub element: String,
    /// Whether the atom is aromatic.
    pub aromatic: bool,
    /// Formal charge.
    pub charge: i32,
    /// Explicit hydrogen count from a bracket atom (`[nH]`, `[NH4+]`).
    pub hydrogens: u8,
    /// Isotope mass number from a bracket atom (`[2H]`, `[13C]`).
    pub isotope: Option<u16>,
    /// Tetrahedral marker: `Some(false)` for `@`, `Some(true)` for `@@`.
    pub stereo: Option<bool>,
}

/// One bond of the graph.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SmilesBond {
    /// First atom.
    pub a: usize,
    /// Second atom.
    pub b: usize,
    /// Bond order (`1`, `2`, `3` or `1.5` for aromatic).
    pub order: f64,
    /// Directional single-bond marker: `Some(true)` for `/`, `Some(false)` for `\`.
    pub direction: Option<bool>,
}

/// A parsed molecular graph.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SmilesMolecule {
    /// Atoms in parse order.
    pub atoms: Vec<SmilesAtom>,
    /// Bonds.
    pub bonds: Vec<SmilesBond>,
}

/// Parses the organic subset of SMILES into a graph.
///
/// Supports atoms `B C N O P S F Cl Br I`, aromatic lower-case atoms, branches
/// `()`, ring closures `1`-`9`, bond symbols `- = # : / \` and charge in
/// brackets (`[NH4+]`). Ring closures above nine use the `%nn` form. Isotope
/// prefixes such as `[2H]` and `[13C]` are parsed and mapped to their element;
/// the isotope label itself is not retained. Attachment points `*` and
/// `[*:n]` become the dummy species `X`, so the fragment library can be parsed
/// and embedded. A bond
/// between two aromatic atoms without an explicit symbol receives the aromatic
/// order `1.5`; explicit symbols keep their order.
/// The 3D embedding (Task 6.1.2) is not implemented here.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty string, an unbalanced branch or
/// ring closure, or an unknown atom.
pub fn parse_smiles(text: &str) -> Result<SmilesMolecule, Error> {
    if text.trim().is_empty() {
        return Err(Error::InvalidInput("SMILES is empty".to_owned()));
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut stack = Vec::new();
    let mut previous: Option<usize> = None;
    let mut rings: std::collections::BTreeMap<String, (usize, Option<bool>)> =
        std::collections::BTreeMap::new();
    let mut order = 1.0;
    let mut explicit = false;
    let mut direction = None;
    let mut characters = text.chars().peekable();
    while let Some(character) = characters.next() {
        match character {
            ' ' | '\t' => {}
            '(' => {
                let Some(current) = previous else {
                    return Err(Error::InvalidInput("branch without an atom".to_owned()));
                };
                stack.push(current);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            ')' => {
                let Some(parent) = stack.pop() else {
                    return Err(Error::InvalidInput("unbalanced branch".to_owned()));
                };
                previous = Some(parent);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '-' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
            }
            '=' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 2.0;
                explicit = true;
            }
            '#' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 3.0;
                explicit = true;
            }
            ':' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.5;
                explicit = true;
            }
            '/' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
                direction = Some(true);
            }
            '\\' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
                direction = Some(false);
            }
            '.' => {
                if previous.is_none() || !rings.is_empty() {
                    return Err(Error::InvalidInput(
                        "a component separator needs a finished component".to_owned(),
                    ));
                }
                previous = None;
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '1'..='9' => {
                let Some(current) = previous else {
                    return Err(Error::InvalidInput(
                        "ring closure without an atom".to_owned(),
                    ));
                };
                let key = character.to_string();
                if let Some((other, opening)) = rings.remove(&key) {
                    push_bond(
                        other,
                        current,
                        order,
                        explicit,
                        direction.or(opening),
                        &atoms,
                        &mut bonds,
                    );
                    order = 1.0;
                    explicit = false;
                    direction = None;
                } else {
                    rings.insert(key, (current, direction));
                    order = 1.0;
                    explicit = false;
                    direction = None;
                }
            }
            '%' => {
                let Some(first) = characters.next() else {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                };
                let Some(second) = characters.next() else {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                };
                if !first.is_ascii_digit() || !second.is_ascii_digit() {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                }
                let Some(current) = previous else {
                    return Err(Error::InvalidInput(
                        "ring closure without an atom".to_owned(),
                    ));
                };
                let key = format!("%{first}{second}");
                if let Some((other, opening)) = rings.remove(&key) {
                    push_bond(
                        other,
                        current,
                        order,
                        explicit,
                        direction.or(opening),
                        &atoms,
                        &mut bonds,
                    );
                    order = 1.0;
                    explicit = false;
                    direction = None;
                } else {
                    rings.insert(key, (current, direction));
                    order = 1.0;
                    explicit = false;
                    direction = None;
                }
            }
            '[' => {
                let mut inner = String::new();
                let mut closed = false;
                for next in characters.by_ref() {
                    if next == ']' {
                        closed = true;
                        break;
                    }
                    inner.push(next);
                }
                if !closed {
                    return Err(Error::InvalidInput("unclosed bracket atom".to_owned()));
                }
                let atom = bracket_atom(&inner)?;
                let index = atoms.len();
                atoms.push(atom);
                attach(
                    previous, index, order, explicit, direction, &atoms, &mut bonds,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '*' => {
                let index = atoms.len();
                atoms.push(SmilesAtom {
                    element: "X".to_owned(),
                    aromatic: false,
                    charge: 0,
                    hydrogens: 0,
                    isotope: None,
                    stereo: None,
                });
                attach(
                    previous, index, order, explicit, direction, &atoms, &mut bonds,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            _ => {
                let (atom, width) = organic_atom(character, &mut characters)?;
                let index = atoms.len();
                atoms.push(atom);
                attach(
                    previous, index, order, explicit, direction, &atoms, &mut bonds,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
                let _ = width;
            }
        }
    }
    if !stack.is_empty() || !rings.is_empty() {
        return Err(Error::InvalidInput(
            "unbalanced branch or ring closure".to_owned(),
        ));
    }
    if atoms.is_empty() {
        return Err(Error::InvalidInput("SMILES has no atoms".to_owned()));
    }
    Ok(SmilesMolecule { atoms, bonds })
}

fn attach(
    previous: Option<usize>,
    index: usize,
    order: f64,
    explicit: bool,
    direction: Option<bool>,
    atoms: &[SmilesAtom],
    bonds: &mut Vec<SmilesBond>,
) {
    if let Some(previous) = previous {
        push_bond(previous, index, order, explicit, direction, atoms, bonds);
    }
}

fn push_bond(
    a: usize,
    b: usize,
    order: f64,
    explicit: bool,
    direction: Option<bool>,
    atoms: &[SmilesAtom],
    bonds: &mut Vec<SmilesBond>,
) {
    bonds.push(SmilesBond {
        a,
        b,
        order: inferred_order(atoms, a, b, order, explicit),
        direction,
    });
}

/// Keeps an explicit bond symbol; otherwise uses the aromatic order `1.5`
/// between two aromatic atoms.
fn inferred_order(atoms: &[SmilesAtom], a: usize, b: usize, order: f64, explicit: bool) -> f64 {
    if explicit {
        return order;
    }
    let aromatic = atoms.get(a).is_some_and(|atom| atom.aromatic)
        && atoms.get(b).is_some_and(|atom| atom.aromatic);
    if aromatic { 1.5 } else { order }
}

fn organic_atom(
    first: char,
    characters: &mut std::iter::Peekable<std::str::Chars<'_>>,
) -> Result<(SmilesAtom, usize), Error> {
    if matches!(first, 'C' | 'c') && characters.peek() == Some(&'l') {
        characters.next();
        return Ok((
            SmilesAtom {
                element: "Cl".to_owned(),
                aromatic: false,
                charge: 0,
                hydrogens: 0,
                isotope: None,
                stereo: None,
            },
            2,
        ));
    }
    if matches!(first, 'B' | 'b') && characters.peek() == Some(&'r') {
        characters.next();
        return Ok((
            SmilesAtom {
                element: "Br".to_owned(),
                aromatic: false,
                charge: 0,
                hydrogens: 0,
                isotope: None,
                stereo: None,
            },
            2,
        ));
    }
    let (element, aromatic) = match first {
        'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' => (first.to_string(), false),
        'b' | 'c' | 'n' | 'o' | 'p' | 's' => (first.to_ascii_uppercase().to_string(), true),
        other => {
            return Err(Error::InvalidInput(format!(
                "unsupported SMILES atom {other:?}"
            )));
        }
    };
    Ok((
        SmilesAtom {
            element,
            aromatic,
            charge: 0,
            hydrogens: 0,
            isotope: None,
            stereo: None,
        },
        1,
    ))
}

fn bracket_atom(inner: &str) -> Result<SmilesAtom, Error> {
    let mut characters = inner.chars().peekable();
    let first = characters
        .next()
        .ok_or_else(|| Error::InvalidInput("empty bracket atom".to_owned()))?;
    if first == '*' {
        return Ok(SmilesAtom {
            element: "X".to_owned(),
            aromatic: false,
            charge: 0,
            hydrogens: 0,
            isotope: None,
            stereo: None,
        });
    }
    let mut first_element = first;
    let mut isotope = None;
    if first.is_ascii_digit() {
        let mut digits = String::new();
        digits.push(first);
        while let Some(next) = characters.peek().copied() {
            if next.is_ascii_digit() {
                digits.push(next);
                characters.next();
            } else {
                break;
            }
        }
        isotope = digits.parse::<u16>().ok();
        first_element = characters
            .next()
            .ok_or_else(|| Error::InvalidInput("bad bracket element".to_owned()))?;
    }
    if !first_element.is_ascii_alphabetic() {
        return Err(Error::InvalidInput("bad bracket element".to_owned()));
    }
    let aromatic = first_element.is_ascii_lowercase();
    let mut element = String::new();
    element.push(if aromatic {
        first_element.to_ascii_uppercase()
    } else {
        first_element
    });
    while element.len() < 2 {
        let Some(next) = characters.peek().copied() else {
            break;
        };
        if !next.is_ascii_lowercase() {
            break;
        }
        element.push(next);
        characters.next();
    }
    if !element.chars().all(|value| value.is_ascii_alphabetic()) {
        return Err(Error::InvalidInput("bad bracket element".to_owned()));
    }
    let mut hydrogens = 0u8;
    let mut stereo = None;
    let mut charge = 0;
    let mut sign = 0;
    while let Some(character) = characters.next() {
        match character {
            '@' => {
                if characters.peek() == Some(&'@') {
                    characters.next();
                    stereo = Some(true);
                } else {
                    stereo = Some(false);
                }
            }
            'H' => {
                let mut count = 1u8;
                if let Some(next) = characters.peek().copied()
                    && next.is_ascii_digit()
                {
                    characters.next();
                    count = next.to_digit(10).unwrap_or(1) as u8;
                }
                hydrogens = count;
            }
            '+' => {
                if sign == 0 {
                    charge = 1;
                } else {
                    charge += 1;
                }
                sign = 1;
            }
            '-' => {
                if sign == 0 {
                    charge = -1;
                } else {
                    charge -= 1;
                }
                sign = -1;
            }
            value if value.is_ascii_digit() && sign != 0 => {
                charge = sign * value.to_digit(10).unwrap_or(0) as i32;
                sign = 0;
            }
            _ => {}
        }
    }
    Ok(SmilesAtom {
        element,
        aromatic,
        charge,
        hydrogens,
        isotope,
        stereo,
    })
}
