//! Runnable RASPA 2.x input set (Task 23.2.3).
//!
//! The layout follows the examples shipped with RASPA2: `simulation.input`,
//! a P1 framework CIF whose type symbols match `pseudo_atoms.def`, the local
//! force field directory and one molecule definition per guest.

use std::collections::BTreeMap;
use std::fmt::Write;

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, Structure, elements::mass_of};

use super::{CUTOFF, HostGuestForceField, force_field, guest_by_name, lennard_jones};

/// Critical constants for the TraPPE guests used by the fugacity model.
const CRITICAL: &[(&str, f64, f64, f64)] = &[
    ("CO2", 304.1282, 7.3773e6, 0.22394),
    ("N2", 126.192, 3.3958e6, 0.0372),
    ("CH4", 190.564, 4.5992e6, 0.01142),
    ("H2", 33.145, 1.2964e6, -0.216),
    ("H2O", 647.096, 22.064e6, 0.3443),
];

/// RASPA export files in their expected relative locations.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RaspaFiles {
    /// `simulation.input` at the run root.
    pub simulation_input: String,
    /// P1 framework CIF.
    pub framework_cif: String,
    /// `forcefield/local/force_field.def`.
    pub force_field: String,
    /// `forcefield/local/force_field_mixing_rules.def`.
    pub mixing_rules: String,
    /// `pseudo_atoms.def` at the run root.
    pub pseudo_atoms: String,
    /// Molecule definitions keyed by file name (for example `CO2.def`).
    pub molecule_definitions: BTreeMap<String, String>,
}

impl RaspaFiles {
    /// Every file with its path relative to the run directory.
    #[must_use]
    pub fn directory_layout(&self) -> Vec<(String, String)> {
        let mut files = vec![
            ("simulation.input".to_owned(), self.simulation_input.clone()),
            ("framework.cif".to_owned(), self.framework_cif.clone()),
            (
                "forcefield/local/force_field.def".to_owned(),
                self.force_field.clone(),
            ),
            (
                "forcefield/local/force_field_mixing_rules.def".to_owned(),
                self.mixing_rules.clone(),
            ),
            ("force_field.def".to_owned(), self.force_field.clone()),
            (
                "force_field_mixing_rules.def".to_owned(),
                self.mixing_rules.clone(),
            ),
            (
                "forcefield/local/pseudo_atoms.def".to_owned(),
                self.pseudo_atoms.clone(),
            ),
            ("pseudo_atoms.def".to_owned(), self.pseudo_atoms.clone()),
            (
                "structures/framework.cif".to_owned(),
                self.framework_cif.clone(),
            ),
        ];
        for (name, text) in &self.molecule_definitions {
            files.push((format!("molecules/{name}"), text.clone()));
            files.push((name.clone(), text.clone()));
        }
        files
    }
}

fn critical(guest: &str) -> (f64, f64, f64) {
    CRITICAL
        .iter()
        .find(|(name, _, _, _)| *name == guest)
        .map_or((300.0, 5.0e6, 0.2), |(_, t, p, w)| (*t, *p, *w))
}

fn write_cif(
    structure: &Structure,
    types: &[String],
    field: &HostGuestForceField,
) -> Result<String, Error> {
    let p1 = structure.p1()?;
    let parameters = p1.lattice.parameters();
    let mut text = String::new();
    writeln!(text, "data_framework").map_err(|error| Error::InvalidInput(error.to_string()))?;
    for (label, value) in [
        ("_cell_length_a", parameters[0]),
        ("_cell_length_b", parameters[1]),
        ("_cell_length_c", parameters[2]),
        ("_cell_angle_alpha", parameters[3]),
        ("_cell_angle_beta", parameters[4]),
        ("_cell_angle_gamma", parameters[5]),
    ] {
        writeln!(text, "{label} {value:.8}")
            .map_err(|error| Error::InvalidInput(error.to_string()))?;
    }
    writeln!(text, "_symmetry_space_group_name_H-M 'P 1'")
        .map_err(|error| Error::InvalidInput(error.to_string()))?;
    writeln!(text, "_symmetry_Int_Tables_number 1")
        .map_err(|error| Error::InvalidInput(error.to_string()))?;
    writeln!(text, "loop_").map_err(|error| Error::InvalidInput(error.to_string()))?;
    for field in [
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
        "_atom_site_charge",
        "_atom_site_occupancy",
    ] {
        writeln!(text, "{field}").map_err(|error| Error::InvalidInput(error.to_string()))?;
    }
    for (index, atom) in p1.atoms.iter().enumerate() {
        let charge = field.hosts.get(index).map_or(0.0, |host| host.charge);
        let kind = types
            .get(index)
            .cloned()
            .unwrap_or_else(|| atom.element.clone());
        writeln!(
            text,
            "{} {kind} {:.8} {:.8} {:.8} {:.6} {:.4}",
            kind,
            atom.frac[0].rem_euclid(1.0),
            atom.frac[1].rem_euclid(1.0),
            atom.frac[2].rem_euclid(1.0),
            charge,
            atom.occupancy
        )
        .map_err(|error| Error::InvalidInput(error.to_string()))?;
    }
    Ok(text)
}

fn guest_types(guest: &super::Guest) -> Vec<String> {
    guest
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| format!("{}_{}{}", atom.element, guest.name, index + 1))
        .collect()
}

fn molecule_definition(guest: &super::Guest, types: &[String]) -> String {
    let (tc, pc, omega) = critical(&guest.name);
    let mut text = String::new();
    let _ = writeln!(
        text,
        "# critical constants: Temperature [T], Pressure [Pa], and Acentric factor [-]"
    );
    let _ = writeln!(text, "{tc}");
    let _ = writeln!(text, "{pc}");
    let _ = writeln!(text, "{omega}");
    let _ = writeln!(text, "# Number Of Atoms\n{}", guest.atoms.len());
    let _ = writeln!(text, "# Number of groups\n1");
    let _ = writeln!(text, "# {}-group\nrigid", guest.name);
    let _ = writeln!(text, "# number of atoms\n{}", guest.atoms.len());
    let _ = writeln!(text, "# atomic positions");
    for (index, (atom, kind)) in guest.atoms.iter().zip(types).enumerate() {
        let _ = writeln!(
            text,
            "{} {kind} {:.6} {:.6} {:.6}",
            index, atom.position[0], atom.position[1], atom.position[2]
        );
    }
    let _ = writeln!(
        text,
        "# Chiral centers Bond  BondDipoles Bend  UrayBradley InvBend  Torsion Imp. Torsion Bond/Bond Stretch/Bend Bend/Bend Stretch/Torsion Bend/Torsion IntraVDW IntraCoulomb\n               0    0            0    0            0       0        0            0         0            0         0               0            0        0            0"
    );
    let _ = writeln!(text, "# Bond stretch: atom n1-n2, type, parameters");
    for index in 1..guest.atoms.len() {
        let _ = writeln!(text, "0 {index} RIGID_BOND");
    }
    // Point out the bond count in the header row above.
    text = text.replacen(
        "\n               0    0            0    0            0       0        0            0         0            0         0               0            0        0            0",
        &format!(
            "\n               0    {}            0    0            0       0        0            0         0            0         0               0            0        0            0",
            guest.atoms.len().saturating_sub(1)
        ),
        1,
    );
    let _ = writeln!(text, "# Number of config moves\n0");
    text
}

fn pseudo_atoms(
    structure: &Structure,
    guest: &super::Guest,
    types: &[String],
    field: &HostGuestForceField,
) -> Result<String, Error> {
    let p1 = structure.p1()?;
    let mut text = String::new();
    let guest_types = guest_types(guest);
    let _ = writeln!(text, "#number of pseudo atoms");
    let _ = writeln!(text, "{}", p1.n_atoms() + guest.atoms.len());
    let _ = writeln!(
        text,
        "#type print as chem oxidation mass charge polarization B-factor radii connectivity anisotropic anisotropic-type tinker-type"
    );
    for (index, atom) in p1.atoms.iter().enumerate() {
        let host = field.hosts.get(index);
        let mass = mass_of(&atom.element)?;
        let charge = host.map_or(0.0, |host| host.charge);
        let radius = host.map_or(1.0, |host| host.sigma / 2.0);
        let _ = writeln!(
            text,
            "{} yes {} {} 0 {mass:.4} {charge:.8} 0.0 1.0 {radius:.3} 0 0 absolute 0",
            types[index], atom.element, atom.element
        );
    }
    for (index, atom) in guest.atoms.iter().enumerate() {
        let mass = mass_of(&atom.element)?;
        let _ = writeln!(
            text,
            "{} yes {} {} 0 {mass:.4} {:.5} 0.0 1.0 {:.3} 0 0 relative 0",
            guest_types[index],
            atom.element,
            atom.element,
            atom.charge,
            atom.sigma / 2.0
        );
    }
    Ok(text)
}

/// Writes a complete RASPA input set.
///
/// The directory layout is [`RaspaFiles::directory_layout`]; the CIF is P1
/// with one type per host atom so the EQeq charges survive the pseudo-atom
/// table.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid options or a missing guest, or
/// the errors of the force field, the P1 expansion or the element masses.
pub fn raspa_input(
    structure: &Structure,
    guest_name: &str,
    temperature: f64,
    pressure: f64,
) -> Result<RaspaFiles, Error> {
    if !temperature.is_finite() || temperature <= 0.0 || !pressure.is_finite() || pressure <= 0.0 {
        return Err(Error::InvalidInput(
            "RASPA needs a positive temperature and pressure".to_owned(),
        ));
    }
    let mut field = force_field(structure)?;
    for host in &mut field.hosts {
        host.charge = (host.charge * 1e5).round() / 1e5;
    }
    let total: f64 = field.hosts.iter().map(|host| host.charge).sum();
    if let Some(last) = field.hosts.last_mut() {
        last.charge = -((total - last.charge) * 1e5).round() / 1e5;
    }
    let residual: f64 = field.hosts.iter().map(|host| host.charge).sum();
    if residual.abs() > 1e-12
        && let Some(first) = field.hosts.first_mut()
    {
        first.charge -= residual;
    }
    let guest = guest_by_name(&field, guest_name)?;
    let host_types = field
        .hosts
        .iter()
        .enumerate()
        .map(|(index, host)| format!("{}_{}", host.element, index + 1))
        .collect::<Vec<_>>();
    let guest_types = guest_types(guest);
    let framework_cif = write_cif(structure, &host_types, &field)?;
    let pseudo_atoms = pseudo_atoms(structure, guest, &host_types, &field)?;
    let mut mixing = String::new();
    let _ = writeln!(mixing, "# general rule for shifted vs truncated\ntruncated");
    let _ = writeln!(mixing, "# general rule tailcorrections\nno");
    let count = host_types.len() + guest.atoms.len();
    let _ = writeln!(mixing, "# number of defined interactions\n{count}");
    let _ = writeln!(mixing, "# type interaction, parameters");
    for (kind, host) in host_types.iter().zip(&field.hosts) {
        let _ = writeln!(
            mixing,
            "{kind} lennard-jones {:.4} {:.4}",
            host.epsilon_k, host.sigma
        );
    }
    for (kind, atom) in guest_types.iter().zip(&guest.atoms) {
        let _ = writeln!(
            mixing,
            "{kind} lennard-jones {:.4} {:.4}",
            atom.epsilon_k, atom.sigma
        );
    }
    let _ = writeln!(
        mixing,
        "# general mixing rule for Lennard-Jones\nLorentz-Berthelot"
    );
    let mut cross = Vec::new();
    for first in 0..field.hosts.len() {
        for second in (first + 1)..field.hosts.len() {
            let a = &field.hosts[first];
            let b = &field.hosts[second];
            let (sigma, epsilon) = lennard_jones(a.sigma, a.epsilon_k, b.sigma, b.epsilon_k);
            cross.push(format!(
                "{} {} lennard-jones {epsilon:.4} {sigma:.4}",
                host_types[first], host_types[second]
            ));
        }
    }
    for (host_index, host) in field.hosts.iter().enumerate() {
        for (guest_index, atom) in guest.atoms.iter().enumerate() {
            let (sigma, epsilon) =
                lennard_jones(host.sigma, host.epsilon_k, atom.sigma, atom.epsilon_k);
            cross.push(format!(
                "{} {} lennard-jones {epsilon:.4} {sigma:.4}",
                host_types[host_index], guest_types[guest_index]
            ));
        }
    }
    for first in 0..guest.atoms.len() {
        for second in (first + 1)..guest.atoms.len() {
            let a = &guest.atoms[first];
            let b = &guest.atoms[second];
            let (sigma, epsilon) = lennard_jones(a.sigma, a.epsilon_k, b.sigma, b.epsilon_k);
            cross.push(format!(
                "{} {} lennard-jones {epsilon:.4} {sigma:.4}",
                guest_types[first], guest_types[second]
            ));
        }
    }
    let mut force_field_text = format!(
        "# rules to overwrite\n0\n# number of defined interactions\n{}\n# type type2 interaction epsilon sigma\n",
        cross.len()
    );
    for line in &cross {
        force_field_text.push_str(line);
        force_field_text.push('\n');
    }
    force_field_text.push_str("# mixing rules to overwrite\n0\n");
    let lattice = structure.lattice();
    let matrix = lattice.matrix();
    let volume = lattice.volume().abs();
    let cross = |first: [f64; 3], second: [f64; 3]| {
        let x = first[1] * second[2] - first[2] * second[1];
        let y = first[2] * second[0] - first[0] * second[2];
        let z = first[0] * second[1] - first[1] * second[0];
        (x * x + y * y + z * z).sqrt()
    };
    let heights = [
        volume / cross(matrix[1], matrix[2]).max(1e-9),
        volume / cross(matrix[0], matrix[2]).max(1e-9),
        volume / cross(matrix[0], matrix[1]).max(1e-9),
    ];
    let cells = heights.map(|height| (2.0 * CUTOFF / height.max(1e-6)).ceil().max(1.0) as u32);
    let simulation_input = format!(
        "SimulationType                MonteCarlo\n\
NumberOfCycles               1000\n\
NumberOfInitializationCycles 200\n\
PrintEvery                  100\n\
Forcefield                  Local\n\
Framework 0\n\
FrameworkName               framework\n\
RemoveAtomNumberCodeFromLabel no\n\
UnitCells                   {cx} {cy} {cz}\n\
ExternalTemperature         {temperature}\n\
ExternalPressure            {pressure_pa}\n\
RandomSeed                  20261210\n\
ChargeMethod                CoulombTruncated\n\
CutOffVDW                   {cutoff}\n\
CutOffCoulomb               {cutoff}\n\
ComputeFugacityCoefficient  no\n\
Component 0 MoleculeName    {guest}\n\
           MoleculeDefinition Local\n\
           TranslationProbability 1.0\n\
           RotationProbability 1.0\n\
           ReinsertionProbability 1.0\n\
           SwapProbability 1.0\n\
           CreateNumberOfMolecules 0\n",
        cx = cells[0],
        cy = cells[1],
        cz = cells[2],
        cutoff = CUTOFF,
        pressure_pa = pressure * 1.0e5,
        guest = guest.name
    );
    let mut molecule_definitions = BTreeMap::new();
    molecule_definitions.insert(
        format!("{}.def", guest.name),
        molecule_definition(guest, &guest_types),
    );
    Ok(RaspaFiles {
        simulation_input,
        framework_cif,
        force_field: force_field_text,
        mixing_rules: mixing,
        pseudo_atoms,
        molecule_definitions,
    })
}
