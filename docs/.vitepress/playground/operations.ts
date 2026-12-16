//! Structure-producing playground operations on the `Structure` handle.
//!
//! Built-in transforms stay on the handle. Builders that only return CIF text
//! are parsed once into a new handle; the playground then works on that
//! handle without returning to text.

export type Params = Record<string, any>

export function runOperation(
  wasm: any,
  structure: any,
  name: string,
  params: Params = {},
): any {
  switch (name) {
    case 'supercell':
      return structure.supercell(params.na ?? 2, params.nb ?? 2, params.nc ?? 2)
    case 'slab':
      return structure.slab(
        params.h ?? 1,
        params.k ?? 0,
        params.l ?? 0,
        params.layers ?? 2,
        params.vacuum ?? 10,
      )
    case 'p1':
      return structure.p1()
    case 'asymmetrize':
      return structure.asymmetrize(params.tolerance ?? 0.001)
    case 'primitive':
      return structure.primitive(params.tolerance ?? 0.001)
    case 'standardize':
      return structure.standardize(params.tolerance ?? 0.001)
    case 'reduce':
      return structure.reduceStructure(params.method ?? 'niggli')
    case 'hydrogens':
      return structure.add_hydrogens(params.distance ?? 1.0)
    case 'graphene':
      return fromCif(
        wasm,
        wasm.build_graphene_text(params.nx ?? 4, params.ny ?? 4, params.layers ?? 1, 3.35, 15),
      )
    case 'nanotube':
      return fromCif(
        wasm,
        wasm.build_nanotube_text(params.n ?? 5, params.m ?? 5, params.length ?? 2, 10),
      )
    case 'c60':
      return fromCif(wasm, wasm.build_c60_text())
    case 'c20':
      return fromCif(wasm, wasm.build_c20_text())
    case 'ribbon':
      return fromCif(
        wasm,
        wasm.build_ribbon_text(params.width ?? 6, params.length ?? 6, params.vacuum ?? 12),
      )
    case 'twist':
      return fromCif(
        wasm,
        wasm.build_twist_text(
          params.n ?? 1,
          params.m ?? 1,
          params.theta ?? 21.79,
          params.layers ?? 2,
        ),
      )
    case 'ztc':
      return fromCif(
        wasm,
        wasm.build_ztc_text(params.samples ?? 16, params.cell ?? 12, params.isovalue ?? 0),
      )
    case 'schwarzite':
      return fromCif(
        wasm,
        wasm.build_schwarzite_text(
          params.samples ?? 16,
          params.cell ?? 12,
          params.isovalue ?? 0,
        ),
      )
    case 'carbon':
      return fromCif(
        wasm,
        wasm.build_carbon_text(
          params.net ?? 'dia',
          params.repeat ?? 1,
          params.density ?? 0.42,
          params.seed ?? 0,
        ),
      )
    case 'polymer':
      return fromCif(
        wasm,
        wasm.build_polymer_text(
          params.smiles ?? 'CC',
          params.monomers ?? 8,
          params.density ?? 1.0,
        ),
      )
    case 'mof':
      return fromCif(
        wasm,
        wasm.build_mof_text(
          params.topology ?? 'pcu',
          params.node ?? 'Zn4O',
          params.linker ?? 'benzene',
        ),
      )
    default:
      throw new Error(`unknown operation ${name}`)
  }
}

function fromCif(wasm: any, text: string): any {
  return wasm.Structure.fromCif(text)
}
