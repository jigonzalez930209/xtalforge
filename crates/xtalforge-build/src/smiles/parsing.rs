//! SMILES atom token parsing.

use super::SmilesAtom;
use xtalforge_core::Error;

pub(super) fn organic_atom(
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

pub(super) fn bracket_atom(inner: &str) -> Result<SmilesAtom, Error> {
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
